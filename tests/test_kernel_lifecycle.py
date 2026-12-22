"""Windows manager and private supervision pipe. Disposable kernels only."""
import asyncio
import io
import os
from types import SimpleNamespace
from unittest.mock import AsyncMock

import nbformat
import pytest

from pancancer_epigenetics import execution_runner as runner


@pytest.mark.parametrize("code,status", [
    (1073741845, "ShutdownRequest"), (1, "SigtermRequest"),
    (0, "SigtermRequest"), (0, "SigkillRequest"),
])
def test_unclean_exit(code, status, monkeypatch):
    manager = runner.VenvKernelManager()
    manager.provisioner = SimpleNamespace(process=SimpleNamespace(poll=lambda: code))
    monkeypatch.setattr(runner.AsyncKernelManager, "shutdown_kernel", AsyncMock())
    manager._shutdown_status = getattr(type(manager._shutdown_status), status)
    with pytest.raises(runner.DeadKernelError, match=str(code)):
        asyncio.run(manager.shutdown_kernel())
    manager.provisioner = None


def test_idle_only_interrupt_guard(monkeypatch):
    manager = runner.VenvKernelManager()
    interrupt = AsyncMock()
    monkeypatch.setattr(runner.AsyncKernelManager, "_async_interrupt_kernel", interrupt)
    async def check():
        await manager._async_interrupt_kernel()
        manager._closing_idle = True
        await manager._async_interrupt_kernel()
        manager._closing_idle = False
        await manager._async_interrupt_kernel()
    asyncio.run(check())
    assert interrupt.await_count == 2


def test_shutdown_stderr_filter():
    data = b"unrelated private content\nIOStream.flush timed out\n"
    data += b"Connection reset by peer [10054] (private/file/signaler.cpp:345)"
    result = runner._shutdown_stderr(io.BytesIO(data * 1000))
    assert "10054" in result and "IOStream.flush timed out" in result
    assert "private" not in result and len(result) <= 512


def test_real_kernel_death_propagates(tmp_path):
    path = tmp_path / "failure.ipynb"
    doc = nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell("import os; os._exit(37)")])
    nbformat.write(doc, path)
    with pytest.raises(runner.DeadKernelError) as caught:
        runner.supervised_execution(path, tmp_path, dict(os.environ))
    info = caught.value.kernel_lifecycle
    assert info["native_exit"] == 37 and "exit=37" in str(caught.value)
    assert info["exception"] == "DeadKernelError" and info["message"]
    assert info["elapsed_seconds"] >= info["shutdown_seconds"] >= 0
