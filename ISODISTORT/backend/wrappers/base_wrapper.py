"""二进制封装基类 - 统一管理 WSL 调用、短路径暂存与错误处理。"""

from __future__ import annotations

import base64
import os
import queue
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import uuid
import weakref
from pathlib import Path

from backend.utils import WrapperRunError, WrapperTimeoutError, get_config

_WSL_WORKSPACE_RE = re.compile(r"/var/tmp/id-[A-Za-z0-9]{8}\Z")
_WIN_DRIVE_RE = re.compile(r"^([A-Za-z]):[\\/](.*)$")
_UTF16_ASCII_RECORDS = (
    (re.compile(rb"(?:[\t\r\x20-\x7e]\x00)*(?:\n\x00|\Z)"), "utf-16-le"),
    (re.compile(rb"(?:\x00[\t\r\x20-\x7e])*(?:\x00\n|\Z)"), "utf-16-be"),
)


class _WslShellWorker:
    """Persistent ``wsl.exe -e sh`` shell eliminating per-command WSL spawn cost."""

    def __init__(self) -> None:
        env = {**os.environ, "WSL_UTF8": "1"}
        self._proc = subprocess.Popen(  # noqa: S603,S607
            ["wsl.exe", "-e", "sh"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, env=env, bufsize=0,
        )
        self._queue: queue.Queue[bytes | None] = queue.Queue()
        self._reader = threading.Thread(target=self._read_loop, daemon=True)
        self._reader.start()
        self._closed = False

    def _read_loop(self) -> None:
        assert self._proc.stdout is not None
        try:
            while line := self._proc.stdout.readline():
                self._queue.put(line)
        finally:
            self._queue.put(None)

    def alive(self) -> bool:
        return not self._closed and self._proc.poll() is None

    def run(self, command: str, *, timeout: float) -> subprocess.CompletedProcess[bytes]:
        if not self.alive():
            raise RuntimeError("Persistent WSL shell is not running")
        tok = uuid.uuid4().hex
        out_marker, err_marker = f"__CRIS_OUT_{tok}__ ".encode("ascii"), f"__CRIS_ERR_{tok}__".encode("ascii")
        script = (
            f"__ef=/tmp/.cris_e_{tok}\n( {command}\n) 2>\"$__ef\"\n__rc=$?\n"
            f"printf '\\n__CRIS_OUT_{tok}__ %d\\n' \"$__rc\"\ncat \"$__ef\" 2>/dev/null\n"
            f"rm -f \"$__ef\"\nprintf '\\n__CRIS_ERR_{tok}__\\n'\n"
        )
        assert self._proc.stdin is not None
        try:
            self._proc.stdin.write(script.encode("utf-8"))
            self._proc.stdin.flush()
        except OSError as exc:
            self.kill()
            raise RuntimeError(f"Persistent WSL shell write failed: {exc}") from exc

        deadline = time.monotonic() + float(timeout)
        out_chunks: list[bytes] = []
        err_chunks: list[bytes] = []
        rc: int | None = None
        state = "out"
        while True:
            rem = deadline - time.monotonic()
            if rem <= 0:
                self.kill()
                raise subprocess.TimeoutExpired(["wsl.exe", "-e", "sh", "-c", command], timeout)
            try:
                line = self._queue.get(timeout=rem)
            except queue.Empty as exc:
                self.kill()
                raise subprocess.TimeoutExpired(["wsl.exe", "-e", "sh", "-c", command], timeout) from exc
            if line is None:
                self.kill()
                return subprocess.CompletedProcess(["wsl.exe", "-e", "sh", "-c", command], self._proc.returncode if self._proc.returncode is not None else 1, b"".join(out_chunks), b"")
            if state == "out":
                if line.startswith(out_marker):
                    tail = line[len(out_marker):].strip()
                    rc, state = (int(tail) if tail.isdigit() else 1), "err"
                else:
                    out_chunks.append(line)
            elif line.startswith(err_marker):
                break
            else:
                err_chunks.append(line)

        raw_out = b"".join(out_chunks).removesuffix(b"\n")
        raw_err = b"".join(err_chunks).removesuffix(b"\n")
        return subprocess.CompletedProcess(["wsl.exe", "-e", "sh", "-c", command], rc if rc is not None else 0, raw_out, raw_err)

    def close(self, *, remove_stage: str = "") -> None:
        if self._closed:
            return
        self._closed = True
        try:
            if self._proc.poll() is None and self._proc.stdin is not None:
                cmd = f"rm -rf -- {shlex.quote(remove_stage)}\nexit\n" if remove_stage and _WSL_WORKSPACE_RE.fullmatch(remove_stage) else "exit\n"
                self._proc.stdin.write(cmd.encode("utf-8"))
                self._proc.stdin.flush()
                self._proc.wait(timeout=2.0)
        except Exception:
            self.kill()

    def kill(self) -> None:
        self._closed = True
        try:
            if self._proc.poll() is None:
                self._proc.kill()
                self._proc.wait(timeout=1.0)
        except Exception:
            pass


def _run_captured_command(args: list[str], *, timeout: float, env: dict[str, str] | None = None) -> subprocess.CompletedProcess[bytes]:
    with tempfile.TemporaryFile(mode="w+b") as stdout, tempfile.TemporaryFile(mode="w+b") as stderr:
        proc = subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr, env=env)  # noqa: S603
        try:
            rc = proc.wait(timeout=timeout)
        except BaseException as exc:
            try:
                proc.kill()
                proc.wait(timeout=1.0)
            except (OSError, subprocess.TimeoutExpired) as cerr:
                raise exc from cerr
            raise
        captured = []
        for stream in (stdout, stderr):
            length = os.fstat(stream.fileno()).st_size
            stream.seek(0)
            captured.append(stream.read(length))
        return subprocess.CompletedProcess(args, rc, *captured)


_DEFAULT_RUN_CAPTURED_COMMAND = _run_captured_command
_DEFAULT_POPEN = subprocess.Popen


def _run_wsl_command(args: list[str], *, timeout: float) -> subprocess.CompletedProcess[bytes]:
    return _run_captured_command(args, timeout=timeout, env={**os.environ, "WSL_UTF8": "1"})


_DEFAULT_RUN_WSL_COMMAND = _run_wsl_command


def _remove_wsl_workspace(path: str, timeout: float) -> None:
    if not _WSL_WORKSPACE_RE.fullmatch(path):
        raise ValueError(f"Refusing to remove an unowned WSL workspace: {path!r}")
    res = _run_wsl_command(["wsl.exe", "-e", "sh", "-c", f"rm -rf -- {shlex.quote(path)}"], timeout=timeout)
    if res.returncode != 0:
        detail = "\n".join(p for raw in (res.stdout, res.stderr) if (p := _decode_process_output(raw)))
        raise WrapperRunError("wsl", res.returncode, detail)


_DEFAULT_REMOVE_WSL_WORKSPACE = _remove_wsl_workspace


def _decode_process_output(raw: bytes, *, diagnostic: bool = True) -> str:
    if not raw:
        return ""
    if not diagnostic:
        decoded = raw.decode("utf-8")
        if "\x00" in decoded:
            raise UnicodeError("WSL stdout contains NUL bytes; UTF-8 text is required")
        return decoded.strip()
    if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
        decoded = raw.decode("utf-16", errors="backslashreplace")
    else:
        parts, pos = [], 0
        while pos < len(raw):
            for pat, enc in _UTF16_ASCII_RECORDS:
                if (m := pat.match(raw, pos)) is not None and m.end() > pos:
                    parts.append(m.group().decode(enc))
                    pos = m.end()
                    break
            else:
                end = raw.find(b"\n", pos)
                end = len(raw) if end < 0 else end + 1
                parts.append(raw[pos:end].decode("utf-8", errors="backslashreplace"))
                pos = end
        decoded = "".join(parts)
    return decoded.replace("\x00", r"\x00").replace("\r\r\n", "\n").replace("\r\n", "\n").strip()


def _wsl_result_detail(result: subprocess.CompletedProcess[str]) -> str:
    return "\n".join(p.strip() for p in (result.stdout, result.stderr) if p and p.strip())


def _is_wsl_access_denied(text: str) -> bool:
    c = text.upper().replace("_", "")
    return "WSL/" in c and "EACCESSDENIED" in c


def _wsl_access_denied_hint() -> str:
    return (
        "Windows 拒绝当前 Python 进程访问 WSL (Wsl/E_ACCESSDENIED)。"
        "本机从 OneDrive 内的 .venv\\Scripts\\python.exe 启动时会稳定触发该限制；"
        "这不是缺少管理员权限，也不应通过反复重启 WSL 处理。请在 CRIS 根目录使用 "
        ".\\run_cris.ps1 <原 Python 参数>，例如 .\\run_cris.ps1 ISODISTORT\\main_web.py。"
    )


class BaseWrapper:
    """ISOTROPY 套件二进制程序封装基类（WSL / Linux 原生双模式）。"""

    def __init__(self) -> None:
        self._init_runtime_state()
        self.cfg = get_config()
        self._mode = self._detect_mode()
        try:
            (self._init_wsl_environment if self._mode == "wsl" else self._init_native_environment)()
        except Exception as exc:
            try:
                self.close()
            except Exception as cerr:
                raise exc from cerr
            raise

    def _init_runtime_state(self) -> None:
        self._runtime_lock = threading.RLock()
        self._closed = False
        self._runtime_used = False
        self._runtime_isodata = None
        self._native_stage = None
        self._wsl_cleanup = None
        self._wsl_worker: _WslShellWorker | None = None
        self._stage_seq = 0
        self._stage_dir = ""
        self._isodata_link = ""

    def _can_use_persistent_wsl(self) -> bool:
        return (
            getattr(self, "_mode", None) == "wsl"
            and subprocess.Popen is _DEFAULT_POPEN
            and _run_captured_command is _DEFAULT_RUN_CAPTURED_COMMAND
            and _run_wsl_command is _DEFAULT_RUN_WSL_COMMAND
            and "_wsl" not in self.__dict__
            and type(self)._wsl is BaseWrapper._wsl
        )

    def _ensure_wsl_worker(self) -> _WslShellWorker:
        w = getattr(self, "_wsl_worker", None)
        if w is None or not w.alive():
            w = self._wsl_worker = _WslShellWorker()
        return w

    def _require_open(self) -> None:
        if self._closed:
            raise RuntimeError("Binary wrapper is closed")

    def close(self) -> None:
        with self._runtime_lock:
            if self._closed:
                return
            self._closed = True
            try:
                worker, self._wsl_worker = getattr(self, "_wsl_worker", None), None
                cleanup, self._wsl_cleanup = self._wsl_cleanup, None
                if (worker is not None and worker.alive() and isinstance(cleanup, weakref.finalize)
                        and cleanup.alive and _remove_wsl_workspace is _DEFAULT_REMOVE_WSL_WORKSPACE):
                    worker.close(remove_stage=self._stage_dir)
                    cleanup.detach()
                else:
                    if worker is not None:
                        worker.close()
                    if cleanup is not None:
                        cleanup()
                if self._native_stage is not None:
                    self._native_stage.cleanup()
            finally:
                if self._runtime_isodata is not None:
                    self._runtime_isodata.cleanup()

    def __enter__(self):
        self._require_open()
        return self

    def __exit__(self, *_exc) -> None:
        self.close()

    def clone_runtime_from(self, source: BaseWrapper) -> None:
        if source is self:
            raise ValueError("Runtime cloning requires two distinct wrappers")
        first, second = sorted((self, source), key=id)
        with first._runtime_lock, second._runtime_lock:
            try:
                self._require_open()
                source._require_open()
                if self._mode != source._mode:
                    raise ValueError("Runtime cloning requires matching execution modes")
                if self._runtime_used or self._runtime_isodata is not None:
                    raise ValueError("Runtime cloning requires a fresh destination wrapper")
                if source._runtime_isodata is not None:
                    self._copy_writable_isodata(Path(source._runtime_isodata.name))
                self._copy_runtime_cache_from(source)
                self._runtime_used = True
            except Exception as exc:
                try:
                    self.close()
                except Exception as cerr:
                    raise exc from cerr
                raise

    def _copy_runtime_cache_from(self, source: BaseWrapper) -> None:
        if self._mode == "native":
            for cache in Path(source._stage_dir).iterdir():
                if not re.fullmatch(r"i\d+\.iso", cache.name, re.IGNORECASE):
                    continue
                if cache.is_symlink() or not cache.is_file():
                    raise ValueError(f"Generated ISO cache is not a regular file: {cache}")
                dst = Path(self._stage_dir) / cache.name
                if dst.exists():
                    raise ValueError(f"Runtime cache destination already exists: {dst}")
                shutil.copy2(cache, dst)
            return
        cmd = (
            f"for f in {shlex.quote(source._stage_dir)}/i*.iso; do "
            '[ -e "$f" ] || continue; name=${f##*/}; digits=${name#i}; digits=${digits%.iso}; '
            'case "$digits" in ""|*[!0-9]*) continue;; esac; [ -f "$f" ] && [ ! -L "$f" ] || exit 2; '
            f'dst={shlex.quote(self._stage_dir)}/"$name"; [ ! -e "$dst" ] || exit 3; cp -- "$f" "$dst" || exit; done'
        )
        res = self._wsl(cmd)
        if res.returncode != 0:
            raise WrapperRunError("wsl", res.returncode, "Cannot clone generated ISO cache: " + _wsl_result_detail(res))

    @staticmethod
    def _detect_mode() -> str:
        if sys.platform.startswith("win"):
            return "wsl"
        if sys.platform.startswith("linux"):
            return "native"
        raise RuntimeError(f"暂不支持平台 {sys.platform}：isobyu 二进制为 Linux ELF 格式，请使用 Windows + WSL 或 Linux 环境。")

    def _init_wsl_environment(self) -> None:
        self._require_open()
        res = self._wsl("umask 077; mktemp -d /var/tmp/id-XXXXXXXX")
        if res.returncode != 0:
            detail = _wsl_result_detail(res)
            if _is_wsl_access_denied(detail):
                detail = f"{detail}\n{_wsl_access_denied_hint()}"
            raise WrapperRunError("wsl", res.returncode, detail or "Cannot create private WSL workspace")
        stage = res.stdout.strip()
        if not _WSL_WORKSPACE_RE.fullmatch(stage):
            raise WrapperRunError("wsl", 1, f"Invalid private WSL workspace: {stage!r}")
        self._stage_dir, self._isodata_link = stage, f"{stage}/data"
        self._wsl_cleanup = weakref.finalize(self, _remove_wsl_workspace, stage, float(self.cfg.timeout))
        self._wsl_link_isodata()

    def _init_native_environment(self) -> None:
        try:
            self._native_stage = tempfile.TemporaryDirectory(prefix="id-", dir="/tmp")
        except OSError as exc:
            raise WrapperRunError("native", 1, f"Cannot create private staging directory: {exc}") from exc
        self._stage_dir = self._native_stage.name
        self._native_binary_cache: dict[Path, tuple[tuple[int, ...], Path]] = {}

    def _native_binary_path(self, binary_path: Path) -> str:
        try:
            src = binary_path.resolve(strict=True)
            if not src.is_file():
                raise OSError(f"Not a regular binary file: {src}")
            if os.access(src, os.X_OK):
                return str(src)
            st = src.stat()
            sig = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
            if (cached := self._native_binary_cache.get(src)) is not None and cached[0] == sig and os.access(cached[1], os.X_OK):
                return str(cached[1])
            fd, fname = tempfile.mkstemp(prefix="b-", dir=self._stage_dir)
            os.close(fd)
            dst = Path(fname)
            try:
                shutil.copyfile(src, dst)
                dst.chmod(0o700)
                if not os.access(dst, os.X_OK):
                    raise OSError(f"Private binary copy is not executable: {dst}")
            except OSError:
                dst.unlink(missing_ok=True)
                raise
            self._native_binary_cache[src] = (sig, dst)
            return str(dst)
        except OSError as exc:
            raise WrapperRunError(binary_path.name, 1, f"Cannot prepare native executable: {exc}") from exc

    def _wsl(self, command: str, timeout: float | None = None) -> subprocess.CompletedProcess:
        self._require_open()
        timeout = timeout if timeout is not None else float(self.cfg.timeout)
        try:
            if self._mode == "wsl":
                if self._can_use_persistent_wsl():
                    with self._runtime_lock:
                        raw = self._ensure_wsl_worker().run(command, timeout=timeout)
                else:
                    raw = _run_wsl_command(["wsl.exe", "-e", "sh", "-c", command], timeout=timeout)  # noqa: S607
                try:
                    stdout = _decode_process_output(raw.stdout or b"", diagnostic=raw.returncode != 0)
                except UnicodeError as exc:
                    detail = "\n".join(p for r in (raw.stdout, raw.stderr) if (p := _decode_process_output(r or b"")))
                    raise WrapperRunError("wsl", raw.returncode, "Unsupported WSL stdout encoding: UTF-8 text is required (WSL_UTF8=1 support is required).\n" + detail) from exc
                return subprocess.CompletedProcess(raw.args, raw.returncode, stdout, _decode_process_output(raw.stderr or b""))
            raw = _run_captured_command(["sh", "-c", command], timeout=timeout)  # noqa: S607
            dec = lambda b: b.decode("utf-8", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
            return subprocess.CompletedProcess(raw.args, raw.returncode, dec(raw.stdout), dec(raw.stderr))
        except subprocess.TimeoutExpired as exc:
            terr = WrapperTimeoutError(command.split(maxsplit=1)[0] if command else "wsl", timeout)
            try:
                self.close()
            except Exception as cerr:
                raise terr from cerr
            raise terr from exc
        except FileNotFoundError as exc:
            raise WrapperRunError("wsl", 1, "未找到 wsl.exe，请先安装并初始化 WSL。") from exc

    def _wsl_link_isodata(self, data_dir_win: str | None = None) -> None:
        if data_dir_win is None:
            data_dir_win = str(self.cfg.resolve_path(self.cfg._cfg["isobyu"]["data_dir"]))
        res = self._wsl(f"ln -sfn {shlex.quote(self._win_to_wsl(data_dir_win))} {shlex.quote(self._isodata_link)}")
        if res.returncode != 0:
            raise WrapperRunError("wsl", res.returncode, _wsl_result_detail(res))

    def _ensure_writable_isodata(self) -> None:
        with self._runtime_lock:
            self._require_open()
            self._copy_writable_isodata()

    def _copy_writable_isodata(self, source: Path | None = None) -> None:
        if self._runtime_isodata is not None:
            return
        if source is None:
            source = Path(self.cfg.resolve_path(self.cfg._cfg["isobyu"]["data_dir"])).resolve()
        if not source.is_dir():
            raise WrapperRunError("iso", 1, f"Cannot prepare private ISODATA: source is not a directory: {source}")
        root = Path(self.cfg.temp_dir)
        root.mkdir(parents=True, exist_ok=True)
        holder = None
        try:
            holder = tempfile.TemporaryDirectory(prefix="isodata-", dir=str(root))
            shutil.copytree(source, Path(holder.name), dirs_exist_ok=True)
            if self._mode == "wsl":
                self._wsl_link_isodata(holder.name)
            self._runtime_isodata = holder
        except (OSError, WrapperRunError, WrapperTimeoutError) as exc:
            if holder is not None:
                holder.cleanup()
            raise WrapperRunError("iso", 1, f"Cannot prepare private writable ISODATA: {exc}") from exc

    def _win_to_wsl(self, win_path: str) -> str:
        if not win_path or win_path.startswith("/") or self._mode != "wsl":
            return win_path
        abs_p = os.path.abspath(win_path)
        if self._can_use_persistent_wsl() and (m := _WIN_DRIVE_RE.match(abs_p)) is not None:
            rest = m.group(2).replace("\\", "/")
            return f"/mnt/{m.group(1).lower()}/{rest}" if rest else f"/mnt/{m.group(1).lower()}"
        try:
            res = _run_wsl_command(["wsl.exe", "wslpath", "-a", abs_p], timeout=30)  # noqa: S607
            wsl_p = _decode_process_output(res.stdout, diagnostic=False)
            if res.returncode == 0 and wsl_p:
                return wsl_p
        except (subprocess.SubprocessError, OSError, UnicodeError):
            pass
        p = Path(abs_p)
        return f"/mnt/{p.drive.rstrip(':').lower()}{str(p).replace(p.drive, '', 1).replace(chr(92), '/')}"

    def _wsl_bin_path(self, binary_path: Path) -> str:
        if self._mode == "native":
            return self._native_binary_path(binary_path)
        t = str(binary_path)
        return t if t.startswith("/") else self._win_to_wsl(t)

    def _stage_text(self, prefix: str, text: str) -> str:
        if self._mode == "wsl" and self._can_use_persistent_wsl():
            self._stage_seq += 1
            dst = f"{self._stage_dir}/{prefix}_{self._stage_seq:x}.in"
            payload = base64.b64encode(text.encode("utf-8")).decode("ascii")
            res = self._wsl(f"printf '%s' {shlex.quote(payload)} | base64 -d > {shlex.quote(dst)} && chmod 600 {shlex.quote(dst)}")
            if res.returncode != 0:
                raise WrapperRunError("wsl", res.returncode, _wsl_result_detail(res))
            return dst
        with tempfile.NamedTemporaryFile(mode="w", suffix=".in", prefix=f"{prefix}_", delete=False, dir=str(self.cfg.temp_dir), encoding="utf-8", newline="\n") as f:
            f.write(text)
            win_p = f.name
        try:
            dst = f"{self._stage_dir}/{prefix}_{os.path.basename(win_p).removesuffix('.in').split('_', 1)[-1]}.in"
            res = self._wsl(f"cp {shlex.quote(self._win_to_wsl(win_p))} {shlex.quote(dst)} && chmod 600 {shlex.quote(dst)}")
            if res.returncode != 0:
                raise WrapperRunError("wsl", res.returncode, _wsl_result_detail(res))
            return dst
        finally:
            try:
                os.remove(win_p)
            except OSError:
                pass

    def _run_program(self, binary_path: Path, input_text: str, input_via_stdin: bool, extra_args: list[str] | None = None, timeout: float | None = None) -> str:
        with self._runtime_lock:
            self._require_open()
            self._runtime_used = True
            return self._run_program_locked(binary_path, input_text, input_via_stdin, extra_args, timeout)

    def _run_program_locked(self, binary_path: Path, input_text: str, input_via_stdin: bool, extra_args: list[str] | None, timeout: float | None) -> str:
        wsl_bin = self._wsl_bin_path(binary_path)
        prefix = "iso" if input_via_stdin else "fs"
        q_args = " ".join(shlex.quote(a) for a in (extra_args or ()))
        if self._can_use_persistent_wsl() and "_stage_text" not in self.__dict__ and type(self)._stage_text is BaseWrapper._stage_text:
            self._stage_seq += 1
            wsl_in = f"{self._stage_dir}/{prefix}_{self._stage_seq:x}.in"
            payload = base64.b64encode(input_text.encode("utf-8")).decode("ascii")
            inv = f"{shlex.quote(wsl_bin)} {q_args} {'< ' if input_via_stdin else ''}{shlex.quote(wsl_in)}"
            cmd = f"printf '%s' {shlex.quote(payload)} | base64 -d > {shlex.quote(wsl_in)} && chmod 600 {shlex.quote(wsl_in)} && export ISODATA={shlex.quote(self._isodata_path())} && cd {shlex.quote(self._stage_dir)} && {inv}"
        else:
            wsl_in = self._stage_text(prefix, input_text)
            inv = f"{shlex.quote(wsl_bin)} {q_args} {'< ' if input_via_stdin else ''}{shlex.quote(wsl_in)}"
            cmd = f"export ISODATA={shlex.quote(self._isodata_path())} && cd {shlex.quote(self._stage_dir)} && {inv}"
        res = self._wsl(cmd, timeout=timeout)
        if res.returncode != 0:
            raise WrapperRunError(binary_path.name, res.returncode, _wsl_result_detail(res))
        return res.stdout

    def _isodata_path(self) -> str:
        rt = getattr(self, "_runtime_isodata", None)
        if self._mode == "wsl":
            return self._isodata_link + "/"
        if rt is not None:
            return str(Path(rt.name)) + os.sep
        return str(Path(str(self.cfg.resolve_path(self.cfg._cfg["isobyu"]["data_dir"])))) + os.sep

    def run_stdin(self, binary_path: Path, input_text: str, extra_args: list[str] | None = None, timeout: float | None = None) -> str:
        return self._run_program(binary_path, input_text, input_via_stdin=True, extra_args=extra_args, timeout=timeout)

    def run_input_file(self, binary_path: Path, input_text: str, extra_args: list[str] | None = None) -> str:
        return self._run_program(binary_path, input_text, input_via_stdin=False, extra_args=extra_args)
