import os
import yaml
import subprocess
import tempfile
import pandas as pd

def load_config(config_path="config.yaml"):
    """读取 YAML 配置文件，提取 blast 相关参数"""
    if os.path.exists(config_path):
        with open(config_path, "r", encoding="utf-8") as f:
            config = yaml.safe_load(f)
            blast_config = config.get("blast", {})
            return {
                "min_ident": blast_config.get("min_identity", 80.0),
                "min_cov": blast_config.get("min_coverage", 70.0),
                "max_evalue": blast_config.get("max_evalue", 1e-5)
            }
    else:
        print(f"[Warning] 未找到配置文件 {config_path}，将使用默认参数。")
        return {"min_ident": 80.0, "min_cov": 70.0, "max_evalue": 1e-5}

def parse_blast_tab(blast_out_file, min_ident=80.0, min_cov=70.0, max_evalue=1e-5):
    """
    解析 BLAST tabular 格式输出，提取达标最佳匹配
    """
    # 检查文件是否为空（BLAST 如果没有找到任何结果，生成的文件可能是空的）
    if os.path.getsize(blast_out_file) == 0:
        print("[!] BLAST 结果为空，没有找到任何匹配。")
        return pd.DataFrame()

    cols = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", 
            "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    
    df = pd.read_csv(blast_out_file, sep="\t", names=cols)
    
    # 计算 Query Coverage
    df["qcov"] = ((df["qend"] - df["qstart"]).abs() + 1) / df["qlen"] * 100
    
    # 过滤条件
    filtered = df[
        (df["pident"] >= min_ident) & 
        (df["qcov"] >= min_cov) & 
        (df["evalue"] <= max_evalue)
    ].copy()
    
    if filtered.empty:
        print("[!] 经过阈值过滤后，没有符合条件的 Hits。")
        return filtered

    # 对每个 query 只取 bitscore 最高的 Top 1 Hit
    top_hits = filtered.sort_values("bitscore", ascending=False).drop_duplicates(subset=["qseqid"])
    return top_hits

def run_blast(input_fasta, db_path, config_path="config.yaml", output_file=None):
    """
    供 pipeline.py 调用的主执行函数：执行 BLAST 并返回 Top Hits DataFrame
    参数:
        input_fasta: 经过 QC 后的 clean.fasta 路径
        db_path: BLAST 数据库路径 (例如 "nt" 或 "/path/to/db")
    """
    print(f"[-] 正在执行序列比对 (BLAST)...")
    params = load_config(config_path)

    # 使用临时文件来存储 BLAST 的原始输出
    with tempfile.NamedTemporaryFile(mode="w+", suffix=".tsv", delete=False) as temp_out:
        temp_out_name = temp_out.name

    try:
        # 构建 BLAST 命令行 (outfmt 6 包含我们需要的所有字段)
        # 注意：这里假设环境中已安装并配置了 blastn 命令行工具
        blast_cmd = [
            "blastn",
            "-query", input_fasta,
            "-db", db_path,
            "-outfmt", "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore",
            "-evalue", str(params["max_evalue"]),
            "-out", temp_out_name,
            "-num_threads", "4"  # 可根据机器配置调整线程数
        ]

        print(f"    调用命令: {' '.join(blast_cmd)}")
        subprocess.run(blast_cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        
        # 解析结果
        top_hits_df = parse_blast_tab(
            temp_out_name, 
            min_ident=params["min_ident"], 
            min_cov=params["min_cov"], 
            max_evalue=params["max_evalue"]
        )

        # 如果用户指定了输出路径，则保存结果
        if output_file and not top_hits_df.empty:
            os.makedirs(os.path.dirname(output_file), exist_ok=True)
            top_hits_df.to_csv(output_file, sep="\t", index=False)
            print(f"[+] 过滤后的 Top Hits 已保存至: {output_file}")

        print(f"[+] 比对完成，共找到 {len(top_hits_df)} 条合格序列的 Top Hit。")
        return top_hits_df

    except subprocess.CalledProcessError as e:
        print(f"[Error] BLAST 执行失败: {e.stderr.decode('utf-8')}")
        return pd.DataFrame()
    finally:
        # 清理临时文件
        if os.path.exists(temp_out_name):
            os.remove(temp_out_name)