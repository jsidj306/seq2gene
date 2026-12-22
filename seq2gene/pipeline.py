import os
import yaml
import pandas as pd
from Bio import SeqIO
from .qc import validate_and_parse_fasta
from .align import parse_blast_tab
from .annotate import fetch_ensembl_annotation, assess_evidence_status

def run_pipeline(input_fasta, config_file="config.yaml", output_dir="results"):
    """
    核心执行流：串联 QC -> BLAST 解析 -> 注释 -> 生成证据表
    """
    # 0. 初始化环境与读取配置
    os.makedirs(output_dir, exist_ok=True)
    if not os.path.exists(config_file):
        raise FileNotFoundError(f"找不到配置文件: {config_file}")
        
    with open(config_file, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    # ==========================================
    # 1. 执行输入序列质控 (QC)
    # ==========================================
    print("[1/4] 执行输入序列质控...")
    valid_seqs, qc_stats = validate_and_parse_fasta(
        input_fasta, 
        min_len=cfg["qc"]["min_length"], 
        allowed_bases=cfg["qc"]["allowed_bases"]
    )
    
    # 将过滤后的合格序列保存，方便后续追溯
    clean_fasta = os.path.join(output_dir, "clean.fasta")
    if valid_seqs:
        SeqIO.write(valid_seqs, clean_fasta, "fasta")

        # ==========================================
    # 2. 执行同源性序列比对与解析
    # ==========================================
    print("[2/4] 执行同源性序列比对...")

    # 主流程当前使用内置 Mock BLAST 表（未调用真实 blastn / 在线注释），明确提示以免误读。
    print("=" * 62)
    print("[PROTOTYPE MOCK MODE] 当前使用内置 Mock BLAST 数据，非真实比对结果。")
    print("  - 真实 blastn 与 Ensembl 在线注释已在 align.py / annotate.py 实现，")
    print("    但 run_pipeline 暂未接入；本输出（含 MOCK_ENSG* 标识）仅用于演示。")
    print("=" * 62)

    # 【Mock 数据】模拟真实 BLAST 输出的 Tabular 格式 (12列)
    blast_mock_out = os.path.join(output_dir, "temp_blast.tsv")
    with open(blast_mock_out, "w") as f:
        # 字段: qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore
        
        # 1. 高质量匹配 TP53 (应该通过过滤，evidence: Confident_Ortholog)
        f.write("seq_01_tp53\tTP53\t99.5\t300\t300\t1200\t1\t300\t100\t400\t0.0\t580\n")
        
        # 2. 局部结构域匹配 EGFR (qcov = 120/350 = 34.2%，低于 70%，被过滤，最终 NO_HIT)
        f.write("seq_02_egfr_domain\tEGFR\t88.0\t120\t350\t3000\t10\t130\t500\t620\t2e-8\t180\n")
        
        # 3. 又是一条 TP53 (测试 pipeline 里的 annotation_cache 是否生效)
        f.write("seq_05_multi_tp53\tTP53\t98.0\t280\t280\t1200\t1\t280\t100\t380\t1e-50\t520\n")
        
        # 4. 未知基因 (测试 annotate 的 Fallback 假数据机制)
        f.write("seq_06_unknown_gene\tUNKNOWN_GENE_XYZ\t99.0\t300\t300\t1000\t1\t300\t1\t300\t1e-100\t600\n")
        
        # 5. seq_03 和 seq_04 因为在 QC 阶段就被干掉了，所以这里不会出现在 BLAST 结果里。
        # 6. seq_07 确实比对了，但 evalue 很差 (被过滤掉)。
        f.write("seq_07_no_hit\tSOME_RANDOM_HIT\t95.0\t100\t100\t1000\t1\t100\t1\t100\t0.1\t50\n")

    top_hits = parse_blast_tab(
        blast_mock_out,
        min_ident=cfg["blast"]["min_identity"],
        min_cov=cfg["blast"]["min_coverage"],
        max_evalue=float(cfg["blast"]["max_evalue"])
    )

    # ==========================================
    # 3. 证据链整合与数据库注释
    # ==========================================
    print("[3/4] 检索数据库注释并评估证据等级...")
    evidence_records = []
    annotation_cache = {}  # 缓存已查询过的基因，避免重复请求 API

    for qc_item in qc_stats:
        qid = qc_item["query_id"]
        
        # 分支 A：QC 没通过的序列
        if qc_item["qc_status"] == "FAIL":
            evidence_records.append({
                "Query_ID": qid, "Status": "QC_FAIL", "Reason": qc_item["reason"],
                "Gene_Symbol": "NA", "Ensembl_ID": "NA", "Coordinates": "NA", 
                "Identity%": "NA", "Coverage%": "NA", "Evidence_Level": "Rejected"
            })
            continue

        # 分支 B：QC 通过，去比对结果里找
        hit = top_hits[top_hits["qseqid"] == qid]
        if hit.empty:
            evidence_records.append({
                "Query_ID": qid, "Status": "NO_HIT", "Reason": "No match above threshold",
                "Gene_Symbol": "NA", "Ensembl_ID": "NA", "Coordinates": "NA",
                "Identity%": "NA", "Coverage%": "NA", "Evidence_Level": "Unmapped"
            })
        else:
            # 分支 C：成功找到匹配，提取 Top 1
            h = hit.iloc[0]
            hit_id = h["sseqid"]
            
            # 查缓存或调 API
            if hit_id not in annotation_cache:
                annotation_cache[hit_id] = fetch_ensembl_annotation(hit_id)
            ann = annotation_cache[hit_id]
            
            # 评估证据等级
            level = assess_evidence_status(h["pident"], h["qcov"], h["evalue"])
            
            evidence_records.append({
                "Query_ID": qid,
                "Status": "MATCHED",
                "Reason": "Hit found",
                "Gene_Symbol": ann["gene_symbol"],
                "Ensembl_ID": ann["ensembl_id"],
                "Coordinates": f"{ann['chromosome']}:{ann['start']}-{ann['end']}({ann['strand']})",
                "Identity%": round(h["pident"], 2),
                "Coverage%": round(h["qcov"], 2),
                "Evidence_Level": level
            })

    # ==========================================
    # 4. 输出最终证据表
    # ==========================================
    print("[4/4] 导出最终证据卡...")
    evidence_df = pd.DataFrame(evidence_records)
    
    out_table = os.path.join(output_dir, "evidence_table.tsv")
    evidence_df.to_csv(out_table, sep="\t", index=False)
    
    print(f"[+] 分析成功！结果已保存至: {out_table}")
    return evidence_df