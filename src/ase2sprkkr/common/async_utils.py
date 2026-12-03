"""Run an application parser coroutine from a synchronous caller."""

import asyncio
from concurrent.futures import ThreadPoolExecutor


def run_coro_sync(coroutine):
    """Use the caller thread unless it already owns a running event loop."""
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        return asyncio.run(coroutine)
    with ThreadPoolExecutor(max_workers=1) as worker:
        return worker.submit(asyncio.run, coroutine).result()
