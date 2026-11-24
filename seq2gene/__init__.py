"""
seq2gene: A command-line tool for sequence QC, BLAST alignment, and gene annotation.
"""

__version__ = "0.1.0"
__author__ = "Duan Junshan"

# 将核心的 pipeline 函数暴露到包级别，方便外部 import
from .pipeline import run_pipeline

# 定义当用户运行 `from seq2gene import *` 时导出的模块
__all__ = ["run_pipeline"]