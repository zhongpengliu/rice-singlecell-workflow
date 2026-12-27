"""参考数据各步共用的路径、MSU7 序列长度和错误类型。只供各步导入。"""
import csv
import struct
import zlib
from pathlib import Path
from zipfile import BadZipFile

# 从本文件的位置确定 01_reference/，项目改名或移动后仍能找到清单和原件。
REFERENCE = Path(__file__).resolve().parents[1]
TABLES = REFERENCE / "tables"
RAW = REFERENCE / "raw"

# 日本晴 MSU7 完整组装，单位为 bp。只有 12 条染色体的文件不属于本版本。
GENOME = {
    "Chr1": 43_270_923, "Chr2": 35_937_250, "Chr3": 36_413_819,
    "Chr4": 35_502_694, "Chr5": 29_958_434, "Chr6": 31_248_787,
    "Chr7": 29_697_621, "Chr8": 28_443_022, "Chr9": 23_012_720,
    "Chr10": 23_207_287, "Chr11": 29_021_106, "Chr12": 27_531_856,
    "ChrUn": 633_585, "ChrSy": 592_136,
}

# 08、11 检查压缩包和表格。GEO 步骤还需要捕获 bigWig 二进制读取错误。
ARCHIVE_ERRORS = (OSError, EOFError, ValueError, TypeError, KeyError, IndexError, BadZipFile, csv.Error, zlib.error)
GEO_ERRORS = (ValueError, OSError, EOFError, KeyError, TypeError, csv.Error, struct.error, zlib.error)


def require(condition, message):
    if not condition:
        raise ValueError(message)
