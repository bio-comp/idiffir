"""Deterministic parallel execution with explicit worker lifecycle and error propagation.

Replaces legacy unbounded ``multiprocessing.Queue.get()`` loops in ``Stat.py``
so worker exceptions, abrupt worker exits, and incomplete task populations
propagate deterministically without hanging.
"""

from __future__ import annotations

import multiprocessing
from collections.abc import Callable, Sequence
from concurrent.futures import FIRST_COMPLETED, Future, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from multiprocessing.context import BaseContext

from iDiffIR.observability import emit_event, emit_exception


class WorkerExecutionError(RuntimeError):
    """Raised when a parallel worker fails, terminates abruptly, or drops a task."""


_MISSING: object = object()


def _execute_serial[T, R](
    worker: Callable[[T], R],
    tasks: Sequence[T],
    *,
    on_result: Callable[[R], None] | None,
    task_label: str,
) -> list[R]:
    """Run ``tasks`` deterministically in-process with failure diagnostics."""
    results: list[R] = []
    try:
        for item in tasks:
            outcome = worker(item)
            results.append(outcome)
            if on_result is not None:
                on_result(outcome)
    except Exception as exc:
        emit_exception("parallel_execution_failed", exc, task_label=task_label, procs=1)
        raise
    emit_event(
        "parallel_execution_completed",
        task_label=task_label,
        completed_tasks=len(results),
        procs=1,
    )
    return results


def _collect_future_result[R](
    finished: Future[R],
    *,
    task_label: str,
    task_index: int,
) -> R:
    """Resolve one finished worker future, translating pool crashes cleanly."""
    try:
        return finished.result()
    except BrokenProcessPool as exc:
        err = WorkerExecutionError(
            f"Worker process terminated abruptly during '{task_label}' (task index {task_index})"
        )
        emit_exception(
            "parallel_execution_worker_crashed",
            err,
            task_label=task_label,
            task_index=task_index,
        )
        raise err from exc
    except Exception as exc:
        emit_exception(
            "parallel_execution_failed",
            exc,
            task_label=task_label,
            task_index=task_index,
        )
        raise


def _execute_pool[T, R](
    worker: Callable[[T], R],
    tasks: Sequence[T],
    *,
    worker_count: int,
    on_result: Callable[[R], None] | None,
    context: BaseContext,
    task_label: str,
) -> list[R]:
    """Run ``tasks`` across a managed process pool preserving input order."""
    total = len(tasks)
    ordered_results: list[object] = [_MISSING] * total
    completed_count = 0

    executor = ProcessPoolExecutor(max_workers=worker_count, mp_context=context)
    pending: dict[Future[R], int] = {}
    try:
        for index, item in enumerate(tasks):
            pending[executor.submit(worker, item)] = index

        while pending:
            done, _ = wait(pending.keys(), return_when=FIRST_COMPLETED)
            for finished in done:
                idx = pending.pop(finished)
                outcome = _collect_future_result(finished, task_label=task_label, task_index=idx)
                ordered_results[idx] = outcome
                completed_count += 1
                if on_result is not None:
                    on_result(outcome)
    finally:
        for remaining in pending:
            remaining.cancel()
        executor.shutdown(wait=True, cancel_futures=True)

    if completed_count != total or any(item is _MISSING for item in ordered_results):
        incomplete_err = WorkerExecutionError(
            f"Incomplete execution for '{task_label}': completed {completed_count}/{total}"
        )
        emit_exception("parallel_execution_incomplete", incomplete_err, task_label=task_label)
        raise incomplete_err

    emit_event(
        "parallel_execution_completed",
        task_label=task_label,
        completed_tasks=completed_count,
        procs=worker_count,
    )
    typed_results: list[R] = []
    for slot in ordered_results:
        assert slot is not _MISSING
        typed_results.append(slot)  # type: ignore[arg-type]
    return typed_results


def execute_tasks[T, R](
    worker: Callable[[T], R],
    tasks: Sequence[T],
    *,
    procs: int = 1,
    on_result: Callable[[R], None] | None = None,
    mp_context: BaseContext | None = None,
    task_label: str = "gene_stats",
) -> list[R]:
    """Execute ``worker`` over ``tasks`` preserving input order and failing fast on errors."""
    if isinstance(procs, bool) or procs < 1:
        raise ValueError(f"procs must be an integer >= 1, got {procs!r}")

    total = len(tasks)
    if total == 0:
        return []

    emit_event(
        "parallel_execution_started",
        task_label=task_label,
        total_tasks=total,
        procs=procs,
    )

    if procs == 1 or total == 1:
        return _execute_serial(worker, tasks, on_result=on_result, task_label=task_label)

    context = mp_context if mp_context is not None else multiprocessing.get_context()
    return _execute_pool(
        worker,
        tasks,
        worker_count=min(procs, total),
        on_result=on_result,
        context=context,
        task_label=task_label,
    )
