"""Launch independent monthly simulations using the current Python environment."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import datetime as dt
import subprocess
import sys
import os

SCRIPT = Path(__file__).resolve().with_name("run_monthly_simulation.py")
DEFAULT_CONFIG = SCRIPT.parents[1] / "config" / "monthly.yaml"


def parse_month(value):
    try:
        year, month = map(int, value.split("-"))
        return dt.date(year, month, 1)
    except (ValueError, TypeError) as exc:
        raise argparse.ArgumentTypeError(f"Expected YYYY-MM: {value}") from exc


def months_between(start, end):
    if start > end:
        raise ValueError("Start month must not follow end month.")
    months = []
    while start <= end:
        months.append(start)
        if start.month == 12:
            start = dt.date(start.year + 1, 1, 1)
        else:
            start = dt.date(start.year, start.month + 1, 1)
    return months


def run_one(month, args, log_dir):
    month_id = month.strftime("%Y-%m")
    log_path = log_dir / f"{args.source}_{month_id}.log"
    command = [
        sys.executable, "-u", str(SCRIPT),
        "--year", str(month.year), "--month", str(month.month),
        "--source", args.source, "--config", str(args.config.resolve()),
    ]
    if args.overwrite:
        command.append("--overwrite")
    print(f"Starting {args.source} {month_id}", flush=True)
    with log_path.open("w") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    status = "SUCCESS" if result.returncode == 0 else "FAILED"
    print(f"{status}: {month_id} | {log_path}", flush=True)
    return month_id, result.returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=str.lower, choices=("opsim", "dp2"), required=True)
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--months", nargs="+", type=parse_month)
    selection.add_argument("--start", type=parse_month)
    parser.add_argument("--end", type=parse_month)
    parser.add_argument("--max-parallel", type=int, default=3)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if args.max_parallel < 1:
        parser.error("--max-parallel must be positive")
    if args.months is not None:
        if args.end is not None:
            parser.error("--end requires --start")
        months = sorted(set(args.months))
    else:
        if args.end is None:
            parser.error("--start requires --end")
        try:
            months = months_between(args.start, args.end)
        except ValueError as exc:
            parser.error(str(exc))
    if not args.config.is_file():
        parser.error(f"Config does not exist: {args.config}")
    if not SCRIPT.is_file():
        parser.error(f"Runner not found: {SCRIPT}")
    session = dt.datetime.now().strftime("%Y%m%d_%H%M%S") + f"_{os.getpid()}"
    log_dir = SCRIPT.parents[1] / "logs" / "monthly_launcher" / session
    log_dir.mkdir(parents=True, exist_ok=False)
    results = {}
    with ThreadPoolExecutor(max_workers=min(args.max_parallel, len(months))) as pool:
        futures = {pool.submit(run_one, month, args, log_dir): month for month in months}
        for future in as_completed(futures):
            month = futures[future]
            try:
                month_id, code = future.result()
            except Exception as exc:
                month_id, code = month.strftime("%Y-%m"), 1
                print(f"FAILED to launch {month_id}: {exc}", flush=True)
            results[month_id] = code
    print("\nSummary:")
    for month_id, code in sorted(results.items()):
        print(f"{month_id}: {'SUCCESS' if code == 0 else 'FAILED'}")
    return 1 if any(results.values()) else 0


if __name__ == "__main__":
    sys.exit(main())
