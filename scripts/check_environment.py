import ctypes
from importlib.metadata import version
import json
import os
import platform
import shutil
import subprocess
import sys

from common import atomic_bytes, configure, json_bytes, parser, request


def physical_memory():
    if os.name == "nt":
        # The second DWORD is memory load, followed by seven 64-bit fields.
        class MemoryStatus(ctypes.Structure):
            _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong), ("total", ctypes.c_ulonglong),
                        ("other", ctypes.c_ulonglong * 6)]

        status = MemoryStatus()
        status.length = ctypes.sizeof(status)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            return status.total
        return None
    return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")


def main():
    command = parser("记录系统、软件、项目磁盘和网络环境")
    command.add_argument("--network", action="store_true", help="实测官方物种索引的网络连通性")
    args = command.parse_args()
    root, settings, _ = configure(args)
    try:
        result = subprocess.run([sys.executable, "-m", "conda", "info", "--envs", "--json"],
                                capture_output=True, check=True, timeout=20)
        conda = json.loads(result.stdout)
    except (subprocess.SubprocessError, ValueError):
        conda = {}
    try:
        result = subprocess.run([settings["curl"], "--version"], capture_output=True, check=True, timeout=15)
        curl_version = result.stdout.decode().splitlines()[0]
    except (OSError, subprocess.SubprocessError):
        curl_version = "NA"
    disk = shutil.disk_usage(root)
    network = "未进行此次网络探测"
    if args.network:
        try:
            request(settings, f"{settings['base_url']}/{settings['species_index']}")
            network = "已连通 Ensembl Plants 官方物种索引"
        except OSError as error:
            network = str(error)
    details = {"操作系统": platform.platform(), "Python": platform.python_version(), "PyYAML": version("PyYAML"),
               "Conda 环境": conda.get("envs", []), "curl": curl_version, "逻辑处理器": os.cpu_count(),
               "物理内存字节": physical_memory(), "项目目录": str(root), "磁盘总字节": disk.total,
               "磁盘可用字节": disk.free, "目录现有条目": sorted(entry.name for entry in root.iterdir()),
               "网络": network}
    atomic_bytes(root / "database/metadata/environment.json", json_bytes(details))
    print(json_bytes(details).decode(), end="")


if __name__ == "__main__":
    main()
