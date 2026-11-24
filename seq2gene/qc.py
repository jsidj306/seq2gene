import os
import yaml
from Bio import SeqIO

def load_config(config_path="config.yaml"):
    """读取 YAML 配置文件，提取 qc 相关参数"""
    if os.path.exists(config_path):
        with open(config_path, "r", encoding="utf-8") as f:
            config = yaml.safe_load(f)
            qc_config = config.get("qc", {})
            return qc_config.get("min_length", 50), qc_config.get("allowed_bases", "ATGCN")
    else:
        print(f"[Warning] 未找到配置文件 {config_path}，将使用默认参数。")
        return 50, "ATGCN"

def validate_and_parse_fasta(fasta_path, min_len=50, allowed_bases="ATGCN"):
    """
    检查 FASTA 文件合法性，返回有效序列和异常序列记录
    """
    if not os.path.exists(fasta_path):
        raise FileNotFoundError(f"输入文件未找到: {fasta_path}")

    valid_records = []
    qc_stats = []
    allowed_set = set(allowed_bases.upper())

    for record in SeqIO.parse(fasta_path, "fasta"):
        seq_str = str(record.seq).upper()
        seq_len = len(seq_str)
        invalid_chars = set(seq_str) - allowed_set
        
        status = "PASS"
        fail_reason = ""

        # 质控逻辑判断
        if seq_len < min_len:
            status = "FAIL"
            fail_reason = f"长度过短 ({seq_len} < {min_len})"
        elif invalid_chars:
            status = "FAIL"
            fail_reason = f"包含非法字符: {','.join(invalid_chars)}"

        # 计算 GC 含量
        gc_content = (seq_str.count("G") + seq_str.count("C")) / seq_len * 100 if seq_len > 0 else 0

        stat_entry = {
            "query_id": record.id,
            "length": seq_len,
            "gc_content": round(gc_content, 2),
            "qc_status": status,
            "reason": fail_reason
        }
        qc_stats.append(stat_entry)

        if status == "PASS":
            valid_records.append(record)

    return valid_records, qc_stats

def run_qc(input_fasta, output_fasta, config_path="config.yaml"):
    """
    供 pipeline.py 调用的主执行函数
    """
    print("[-] 正在进行序列质控 (QC)...")
    
    # 1. 加载配置
    min_len, allowed_bases = load_config(config_path)
    
    # 2. 执行校验
    valid_records, stats = validate_and_parse_fasta(input_fasta, min_len, allowed_bases)
    
    # 3. 统计汇总
    total_count = len(stats)
    passed_count = len(valid_records)
    failed_count = total_count - passed_count
    
    print(f"    共读取序列: {total_count} 条")
    print(f"    质控通过: {passed_count} 条")
    print(f"    质控失败: {failed_count} 条")
    
    # 4. 保存合格序列到 clean.fasta
    if passed_count > 0:
        # 确保输出目录存在
        os.makedirs(os.path.dirname(output_fasta), exist_ok=True)
        SeqIO.write(valid_records, output_fasta, "fasta")
        print(f"[+] 合格序列已保存至: {output_fasta}")
    else:
        print("[!] 警告: 没有序列通过质控，未生成输出文件。")
        
    return stats