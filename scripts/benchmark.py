"""
Load testing and benchmarking utility script.

Measures endpoint latency (Average, P95, P99) and throughput (Requests/sec)
across configurable request counts (10, 100, 1000).
"""

import argparse
import concurrent.futures
import math
import sys
import time
from typing import Dict, List

import requests

DEFAULT_BASE_URL = "http://localhost:5001"
TEST_SMILES = "CC(=O)OC1=CC=CC=C1C(=O)O"  # Aspirin


def run_benchmark(
    base_url: str,
    total_requests: int,
    concurrency: int = 10,
    endpoint: str = "/api/v1/molecular-intelligence",
) -> Dict[str, float]:
    """
    Execute load benchmark against API endpoint.

    Args:
        base_url: Application base URL.
        total_requests: Total request count to execute.
        concurrency: Number of concurrent worker threads.
        endpoint: Endpoint path to benchmark.

    Returns:
        Dict of benchmark metrics (avg_ms, p95_ms, p99_ms, rps).
    """
    url = f"{base_url.rstrip('/')}/{endpoint.lstrip('/')}"
    payload: Dict[str, str] = {"smiles": TEST_SMILES}
    if "affinity" in endpoint:
        payload["target_symbol"] = "EGFR"
    headers = {"Content-Type": "application/json"}

    latencies: List[float] = []
    session = requests.Session()

    def send_request() -> float:
        t0 = time.time()
        resp = session.post(url, json=payload, headers=headers, timeout=10)
        t1 = time.time()
        if resp.status_code != 200:
            raise RuntimeError(f"HTTP {resp.status_code}: {resp.text}")
        return t1 - t0

    start_wall = time.time()

    with concurrent.futures.ThreadPoolExecutor(max_workers=concurrency) as executor:
        futures = [executor.submit(send_request) for _ in range(total_requests)]
        for f in concurrent.futures.as_completed(futures):
            try:
                latencies.append(f.result())
            except Exception as e:
                print(f"Request failed: {e}", file=sys.stderr)

    total_wall = time.time() - start_wall

    if not latencies:
        return {
            "total": 0,
            "wall_sec": round(total_wall, 2),
            "avg_ms": 0.0,
            "p95_ms": 0.0,
            "p99_ms": 0.0,
            "rps": 0.0,
        }

    sorted_lat = sorted(latencies)
    count = len(sorted_lat)
    avg_ms = round((sum(sorted_lat) / count) * 1000, 2)
    p95_idx = max(0, math.ceil(count * 0.95) - 1)
    p99_idx = max(0, math.ceil(count * 0.99) - 1)
    p95_ms = round(sorted_lat[p95_idx] * 1000, 2)
    p99_ms = round(sorted_lat[p99_idx] * 1000, 2)
    rps = round(count / total_wall, 2)

    return {
        "total": count,
        "wall_sec": round(total_wall, 2),
        "avg_ms": avg_ms,
        "p95_ms": p95_ms,
        "p99_ms": p99_ms,
        "rps": rps,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Drug-Target Visualizer Load Benchmarking Tool")
    parser.add_argument("--url", default=DEFAULT_BASE_URL, help="Base server URL")
    parser.add_argument(
        "--endpoint", default="/api/v1/molecular-intelligence", help="Target API endpoint path"
    )
    parser.add_argument("--concurrency", type=int, default=10, help="Concurrency workers")
    args = parser.parse_args()

    print("=" * 65)
    print(f" Drug-Target Visualizer Load Benchmark | Target: {args.url}{args.endpoint}")
    print("=" * 65)

    for n in [10, 100, 1000]:
        print(f"\n▶ Benchmarking {n} requests (concurrency={args.concurrency})...")
        try:
            res = run_benchmark(args.url, n, concurrency=args.concurrency, endpoint=args.endpoint)
            print(f"  Completed : {res['total']} requests in {res['wall_sec']}s")
            print(f"  Average   : {res['avg_ms']} ms")
            print(f"  P95       : {res['p95_ms']} ms")
            print(f"  P99       : {res['p99_ms']} ms")
            print(f"  Throughput: {res['rps']} req/sec")
        except Exception as e:
            print(f"  Error running benchmark for {n} requests: {e}")

    print("\n" + "=" * 65)


if __name__ == "__main__":
    main()
