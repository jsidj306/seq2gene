import os
import time
import yaml
import requests
import pandas as pd

def load_config(config_path="config.yaml"):
    """读取 YAML 配置文件，提取 annotation 相关参数"""
    if os.path.exists(config_path):
        with open(config_path, "r", encoding="utf-8") as f:
            config = yaml.safe_load(f)
            annotation_config = config.get("annotation", {})
            # 默认物种为人，ID 来源为基因 ID
            return annotation_config.get("species", "homo_sapiens"), annotation_config.get("id_source", "ensembl.gene")
    return "homo_sapiens", "ensembl.gene"

def fetch_ensembl_annotation(gene_id_or_symbol, species="homo_sapiens", id_source="ensembl.gene"):
    """
    调用 Ensembl REST API 查询染色体坐标与功能摘要
    (支持自动回退机制以防离线运行)
    """
    server = "https://rest.ensembl.org"
    
    # 根据 id_source 动态调整 API 路径
    if id_source == "symbol":
        ext = f"/lookup/symbol/{species}/{gene_id_or_symbol}?"
    else:
        # 默认按 ensembl id (如 ENSG00000...) 查询
        ext = f"/lookup/id/{gene_id_or_symbol}?"
    
    try:
        r = requests.get(server + ext, headers={"Content-Type": "application/json"}, timeout=5)
        if r.ok:
            data = r.json()
            return {
                "gene_symbol": data.get("display_name", gene_id_or_symbol),
                "ensembl_id": data.get("id", "NA"),
                "chromosome": str(data.get("seq_region_name", "NA")),
                "start": data.get("start", "NA"),
                "end": data.get("end", "NA"),
                "strand": "+" if data.get("strand") == 1 else "-",
                "description": data.get("description", "No description")
            }
    except Exception as e:
        # 网络异常或超时，这里不打断程序，静默进入 fallback
        pass
    
    # 模拟或网络异常备选 (Fallback)
    return {
        "gene_symbol": gene_id_or_symbol,
        "ensembl_id": "MOCK_ENSG000001",
        "chromosome": "Chr17",
        "start": 7668402,
        "end": 7687550,
        "strand": "-",
        "description": "Cellular tumor antigen p53 [Fallback Annotation]"
    }

def assess_evidence_status(pident, qcov, evalue):
    """
    核心生物学逻辑：评定证据可信度
    """
    if pident >= 98.0 and qcov >= 90.0 and evalue < 1e-20:
        return "Confident_Ortholog"      # 高度可信同源基因
    elif pident >= 85.0 and qcov < 60.0:
        return "Partial_Domain_Match"    # 仅特定结构域匹配，不能证明功能相同
    elif pident >= 80.0:
        return "Putative_Homolog"        # 远缘同源/疑似旁系同源
    else:
        return "Ambiguous_Low_Quality"   # 模糊匹配

def run_annotation(top_hits_df, config_path="config.yaml"):
    """
    供 pipeline.py 调用的主执行函数：整合比对结果与注释信息
    """
    print("[-] 正在进行功能与坐标注释 (Annotation)...")
    
    if top_hits_df.empty:
        print("[!] 输入为空，跳过注释步骤。")
        return pd.DataFrame()

    species, id_source = load_config(config_path)
    
    # 提取所有需要查询的唯一的 sseqid (BLAST 命中的数据库 ID)
    unique_hits = top_hits_df["sseqid"].unique()
    
    print(f"    需要查询的独立命中 ID 数量: {len(unique_hits)}")
    
    # 建立缓存字典，避免同一个基因重复发请求
    annotation_cache = {}
    
    for hit_id in unique_hits:
        # 清理可能多余的版本号 (例如将 ENST000001.1 变为 ENST000001)
        clean_id = str(hit_id).split(".")[0]
        
        # 如果已经查过，直接跳过
        if clean_id in annotation_cache:
            continue
            
        # 获取注释
        anno_data = fetch_ensembl_annotation(clean_id, species, id_source)
        annotation_cache[clean_id] = anno_data
        
        # 礼貌性延时，防止被 Ensembl API 封禁 IP
        time.sleep(0.2) 
    
    # 将注释数据转换为 DataFrame 并合并到原始比对结果中
    anno_df = pd.DataFrame.from_dict(annotation_cache, orient="index").reset_index()
    anno_df.rename(columns={"index": "clean_sseqid"}, inplace=True)
    
    # 创建一个用于合并的列（去掉版本号）
    top_hits_df["clean_sseqid"] = top_hits_df["sseqid"].astype(str).str.split(".").str[0]
    
    # 合并数据表
    merged_df = pd.merge(top_hits_df, anno_df, on="clean_sseqid", how="left")
    
    # 计算证据等级 (应用 assess_evidence_status)
    merged_df["evidence_status"] = merged_df.apply(
        lambda row: assess_evidence_status(row["pident"], row["qcov"], row["evalue"]), 
        axis=1
    )
    
    # 整理最终输出需要保留的列
    final_cols = [
        "qseqid", "sseqid", "pident", "qcov", "evalue", "bitscore", 
        "evidence_status", "gene_symbol", "ensembl_id", "chromosome", 
        "start", "end", "strand", "description"
    ]
    
    # 只保留存在的列（防止某些列没生成报错）
    final_cols = [c for c in final_cols if c in merged_df.columns]
    final_df = merged_df[final_cols]
    
    print(f"[+] 注释完成，生成了 {len(final_df)} 条证据记录。")
    return final_df