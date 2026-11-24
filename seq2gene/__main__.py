import argparse
import sys
import os
from .pipeline import run_pipeline

def main():
    # 1. 创建命令行参数解析器
    parser = argparse.ArgumentParser(
        prog="seq2gene",
        description="seq2gene: 从核酸序列到基因注释的自动化证据链评估工具",
        epilog="Example: python -m seq2gene -i data/sample.fasta -c config.yaml -o results"
    )

    # 2. 定义接受的参数
    parser.add_argument(
        "-i", "--input", 
        required=True, 
        help="输入的候选序列 FASTA 文件路径 (必需)"
    )
    
    parser.add_argument(
        "-c", "--config", 
        default="config.yaml", 
        help="YAML 配置文件路径 (默认: config.yaml)"
    )
    
    parser.add_argument(
        "-o", "--output", 
        default="results", 
        help="输出结果文件夹路径 (默认: results)"
    )

    # 3. 解析参数
    args = parser.parse_args()

    # 4. 检查输入文件是否存在
    if not os.path.exists(args.input):
        print(f"[Error] 输入文件不存在: {args.input}", file=sys.stderr)
        sys.exit(1)

    # 5. 打印启动信息
    print("=" * 50)
    print(f" 🧬 seq2gene v0.1.0")
    print(f" 输入文件: {args.input}")
    print(f" 配置文件: {args.config}")
    print(f" 输出目录: {args.output}")
    print("=" * 50)

    # 6. 捕获可能发生的异常并调用主流程
    try:
        # 调用 pipeline.py 中的主函数
        run_pipeline(
            input_fasta=args.input, 
            config_file=args.config, 
            output_dir=args.output
        )
    except Exception as e:
        print(f"\n[Error] 程序运行过程中发生错误: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()