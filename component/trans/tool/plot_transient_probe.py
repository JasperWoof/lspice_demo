#!/usr/bin/env python3
"""Plot transient tables generated from .PROBE variables."""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


def default_output_path(netlist: Path) -> Path:
    repo_output = Path("component/trans/test/output")
    if repo_output.is_dir():
        return repo_output / f"{netlist.stem}_probe.png"
    return netlist.with_name(f"{netlist.stem}_probe.png")


def parse_transient_table(stdout: str) -> tuple[list[str], list[list[float]]]:
    headers: list[str] | None = None
    rows: list[list[float]] = []

    for line in stdout.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("# time"):
            headers = stripped[1:].split()
            rows.clear()
            continue
        if headers is None:
            continue

        parts = stripped.split()
        if len(parts) != len(headers):
            continue
        try:
            rows.append([float(part) for part in parts])
        except ValueError:
            continue

    if headers is None:
        raise RuntimeError("lspice_transient 输出中没有找到 '# time' 表头")
    if not rows:
        raise RuntimeError("lspice_transient 输出中没有 transient 数据行")
    if len(headers) < 2:
        raise RuntimeError("没有可绘制变量；请在网表中添加 .PROBE")

    return headers, rows


def run_transient(executable: Path, netlist: Path) -> str:
    completed = subprocess.run(
        [str(executable), str(netlist)],
        check=False,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    if completed.returncode != 0:
        raise RuntimeError(completed.stderr.strip() or "lspice_transient 执行失败")
    return completed.stdout


def read_table(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def plot(headers: list[str], rows: list[list[float]], output: Path) -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/lspice_matplotlib")
    os.environ.setdefault("XDG_CACHE_HOME", "/tmp/lspice_cache")
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("需要安装 matplotlib 才能画图: python3 -m pip install matplotlib") from exc

    time = [row[0] for row in rows]
    for col, name in enumerate(headers[1:], start=1):
        values = [row[col] for row in rows]
        plt.plot(time, values, label=name)

    plt.xlabel("time (s)")
    plt.ylabel("value")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()

    output.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output, dpi=160)
    plt.show()


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run lspice transient analysis and plot .PROBE variables.",
    )
    parser.add_argument("netlist", type=Path)
    parser.add_argument(
        "--table",
        type=Path,
        help="plot an existing transient table instead of running lspice_transient",
    )
    parser.add_argument(
        "--exe",
        type=Path,
        default=Path("./build/lspice_transient"),
        help="lspice_transient executable path",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="output image path, default: component/trans/test/output/<netlist>_probe.png",
    )
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    output = args.output or default_output_path(args.netlist)
    stdout = read_table(args.table) if args.table else run_transient(args.exe, args.netlist)
    headers, rows = parse_transient_table(stdout)
    plot(headers, rows, output)
    if not args.quiet:
        print(f"wrote {output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
