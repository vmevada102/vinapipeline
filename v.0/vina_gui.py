#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vina Pipeline GUI
=================
Desktop front-end for https://github.com/vmevada102/vinapipeline

Put this file in the root of the cloned repository (next to vina_pipeline.sh)
and start it from the conda environment you created for the pipeline:

    conda activate vina_pipeline
    python vina_gui.py

Only the Python standard library is needed for the GUI itself (Tkinter).

What it replaces
----------------
vina_pipeline.sh asks four questions (ligand / receptor / config folders and
Top-N) and then docks with GNU Parallel.  The GUI:

  * asks the same questions with folder pickers and validates them,
  * docks natively (one Vina process per ligand, resume-safe, N workers you
    choose, live progress bar, Stop button),
  * runs the *original* analysis code that is embedded in vina_pipeline.sh
    (it is extracted at run time, so the GUI stays in sync with the repo),
  * runs analysis_pipeline.py (final integrated ranking, Excel + PDF),
  * optionally runs final_parallel_screener_stable.py (gnina rescoring) and
    Convert_ligand_files/ligand_prepare_advanced.py (ligand preparation),
  * edits Vina grid-box config files, and
  * browses results (CSV tables, PNG figures) without leaving the app.
"""

import csv
import glob
import importlib.util
import json
import os
import platform
import queue
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import tkinter as tk
from tkinter import filedialog, messagebox, ttk

APP_NAME = "Vina Pipeline GUI"
APP_DIR = Path(__file__).resolve().parent
SETTINGS_FILE = Path.home() / ".vina_pipeline_gui.json"
IS_WIN = sys.platform.startswith("win")
SCORE_RE = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)")


# =============================================================================
# Pure helpers (no GUI) - easy to test
# =============================================================================
def extract_embedded_python(sh_text):
    """Return the python program embedded in vina_pipeline.sh as `python << EOF`.

    The heredoc is unquoted, so bash would turn  \\\\ -> \\  and drop
    backslash-newline before python sees it.  We reproduce exactly that.
    """
    m = re.search(r"^python3?\s*<<\s*EOF\s*$", sh_text, re.M)
    if not m:
        raise ValueError("Could not find 'python << EOF' block in the pipeline script.")
    rest = sh_text[m.end():].lstrip("\n")
    end = re.search(r"^EOF\s*$", rest, re.M)
    if not end:
        raise ValueError("Embedded python block has no closing EOF.")
    body = rest[: end.start()]
    warn = bool(re.search(r"(?<!\\)[$`]", body))
    body = re.sub(r"\\(\n|[\\$`])", lambda mo: "" if mo.group(1) == "\n" else mo.group(1), body)
    return body, warn


def resolve(project, p):
    p = Path(os.path.expanduser(str(p)))
    return p if p.is_absolute() else Path(project) / p


def find_exe(name, extra=""):
    if extra and Path(extra).exists():
        return str(Path(extra))
    return shutil.which(name)


def read_config(path):
    """Parse a Vina config file -> (ordered dict, raw lines)."""
    vals, lines = {}, []
    if Path(path).exists():
        lines = Path(path).read_text().splitlines()
        for ln in lines:
            m = re.match(r"^\s*([A-Za-z_]+)\s*=\s*(.*?)\s*$", ln)
            if m:
                vals[m.group(1)] = m.group(2)
    return vals, lines


def write_config(path, new_vals):
    """Update keys in place, append missing ones, keep everything else."""
    _, lines = read_config(path)
    seen = set()
    out = []
    for ln in lines:
        m = re.match(r"^(\s*)([A-Za-z_]+)(\s*=\s*)(.*)$", ln)
        if m and m.group(2) in new_vals:
            out.append(f"{m.group(2)} = {new_vals[m.group(2)]}")
            seen.add(m.group(2))
        else:
            out.append(ln)
    for k, v in new_vals.items():
        if k not in seen:
            out.append(f"{k} = {v}")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(out) + "\n")


def scan_project(project, lig_dir, rec_dir, cfg_dir, out_root=None):
    """Count inputs and docking progress for every receptor."""
    ligs = sorted(glob.glob(str(resolve(project, lig_dir) / "*.pdbqt")))
    recs = sorted(glob.glob(str(resolve(project, rec_dir) / "*.pdbqt")))
    rows = []
    for r in recs:
        name = Path(r).stem
        cfg = resolve(project, cfg_dir) / f"{name}_config.txt"
        docked = 0
        out = Path(out_root or project) / "results" / "docking" / name
        for l in ligs:
            lf = out / f"{Path(l).stem}_log.txt"
            if lf.exists() and lf.stat().st_size > 0:
                docked += 1
        rows.append({"receptor": name, "path": r, "cfg": cfg, "has_cfg": cfg.exists(),
                     "docked": docked, "total": len(ligs)})
    return ligs, recs, rows


def open_path(p):
    p = str(p)
    try:
        if IS_WIN:
            os.startfile(p)  # noqa
        elif sys.platform == "darwin":
            subprocess.Popen(["open", p])
        else:
            subprocess.Popen(["xdg-open", p])
    except Exception as e:  # pragma: no cover
        messagebox.showerror(APP_NAME, f"Could not open {p}\n{e}")


# =============================================================================
# Background runner
# =============================================================================
class Runner:
    """Runs stages in a worker thread; talks to the GUI only through a queue."""

    def __init__(self, q):
        self.q = q
        self.cancel = threading.Event()
        self.procs = set()
        self.lock = threading.Lock()
        self.thread = None

    # ---- messaging
    def log(self, text):
        self.q.put(("log", text))

    def progress(self, done, total, label=""):
        self.q.put(("progress", done, total, label))

    @property
    def running(self):
        return self.thread is not None and self.thread.is_alive()

    # ---- process handling
    def _popen(self, cmd, cwd, env=None, stdout=subprocess.PIPE, stdin=None):
        kw = dict(cwd=str(cwd), env=env, stdout=stdout, stderr=subprocess.STDOUT,
                  stdin=stdin, text=True, bufsize=1, errors="replace")
        if IS_WIN:
            kw["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP
        else:
            kw["start_new_session"] = True
        p = subprocess.Popen(cmd, **kw)
        with self.lock:
            self.procs.add(p)
        return p

    def _release(self, p):
        with self.lock:
            self.procs.discard(p)

    def run_process(self, cmd, cwd, env=None, stdin_text=None):
        """Run a command, stream its output to the log, return the exit code."""
        self.log("$ " + " ".join(str(c) for c in cmd) + "\n")
        full_env = dict(os.environ, PYTHONUNBUFFERED="1", MPLBACKEND="Agg")
        if env:
            full_env.update(env)
        try:
            p = self._popen(cmd, cwd, full_env, stdin=subprocess.PIPE if stdin_text is not None else None)
        except FileNotFoundError as e:
            self.log(f"[ERROR] {e}\n")
            return 127
        if stdin_text is not None:
            try:
                p.stdin.write(stdin_text)
                p.stdin.close()
            except Exception:
                pass
        for line in p.stdout:
            self.log(line)
        rc = p.wait()
        self._release(p)
        return rc

    def stop(self):
        self.cancel.set()
        with self.lock:
            procs = list(self.procs)
        for p in procs:
            self._kill(p, hard=False)
        if procs:
            threading.Timer(5.0, lambda: [self._kill(p, hard=True) for p in procs if p.poll() is None]).start()

    @staticmethod
    def _kill(p, hard):
        try:
            if IS_WIN:
                subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)],
                               capture_output=True)
            else:
                os.killpg(os.getpgid(p.pid), signal.SIGKILL if hard else signal.SIGTERM)
        except Exception:
            pass

    # ---- stage runner
    def start(self, stages, title):
        """stages: list of (label, callable() -> bool)."""
        if self.running:
            return False
        self.cancel.clear()

        def work():
            t0 = time.time()
            ok = True
            self.log(f"\n===== {title} =====\n")
            for label, fn in stages:
                if self.cancel.is_set():
                    ok = False
                    break
                self.log(f"\n--- {label} ---\n")
                self.q.put(("stage", label))
                try:
                    if not fn():
                        ok = False
                        break
                except Exception as e:
                    self.log(f"[ERROR] {label}: {e!r}\n")
                    ok = False
                    break
            state = "CANCELLED" if self.cancel.is_set() else ("FINISHED" if ok else "FAILED")
            self.log(f"\n===== {state} in {time.time() - t0:0.1f} s =====\n")
            self.q.put(("done", ok and not self.cancel.is_set()))

        self.thread = threading.Thread(target=work, daemon=True)
        self.thread.start()
        return True

    # ---- docking stage (replacement for the GNU-parallel loop)
    def dock_all(self, project, vina, lig_dir, rec_dir, cfg_dir, jobs, out_root=None):
        project = Path(project)
        out_root = Path(out_root or project)
        ligs, recs, _ = scan_project(project, lig_dir, rec_dir, cfg_dir, out_root)
        if not ligs:
            self.log("[ERROR] No ligand .pdbqt files found.\n")
            return False
        if not recs:
            self.log("[ERROR] No receptor .pdbqt files found.\n")
            return False

        todo, done, nocfg = [], 0, []
        for r in recs:
            rname = Path(r).stem
            cfg = resolve(project, cfg_dir) / f"{rname}_config.txt"
            if not cfg.exists():
                nocfg.append(rname)
                continue
            outdir = out_root / "results" / "docking" / rname
            outdir.mkdir(parents=True, exist_ok=True)
            for l in ligs:
                lname = Path(l).stem
                log = outdir / f"{lname}_log.txt"
                if log.exists() and log.stat().st_size > 0:
                    done += 1
                else:
                    todo.append((r, l, str(cfg), outdir, lname))
        for n in nocfg:
            self.log(f"[WARN] No config '{n}_config.txt' - receptor {n} skipped.\n")
        total = done + len(todo)
        self.log(f"Receptors: {len(recs) - len(nocfg)}  Ligands: {len(ligs)}  "
                 f"already done: {done}  to dock: {len(todo)}  workers: {jobs}\n")
        self.progress(done, total, "docking")
        if not todo:
            self.log("Nothing to dock - all jobs already complete (resume mode).\n")
            return True

        state = {"done": done, "failed": 0}
        t0 = time.time()
        base = done

        def one(job):
            if self.cancel.is_set():
                return
            r, l, cfg, outdir, lname = job
            tmp_log = outdir / f"{lname}_log.txt.part"
            final_log = outdir / f"{lname}_log.txt"
            cmd = [vina, "--receptor", r, "--ligand", l, "--config", cfg, "--cpu", "1",
                   "--out", str(outdir / f"{lname}_out.pdbqt")]
            rc = -1
            try:
                with open(tmp_log, "w") as fh:
                    p = self._popen(cmd, project, stdout=fh)
                    rc = p.wait()
                    self._release(p)
            except Exception as e:
                self.log(f"[ERROR] {Path(r).stem}/{lname}: {e}\n")
            with self.lock:
                if rc == 0 and not self.cancel.is_set():
                    os.replace(tmp_log, final_log)      # only complete runs count as done
                else:
                    state["failed"] += 1
                    if not self.cancel.is_set():
                        err = outdir / f"{lname}_error.txt"
                        try:
                            shutil.move(str(tmp_log), str(err))
                        except Exception:
                            pass
                        self.log(f"[FAIL] {Path(r).stem} / {lname} (exit {rc}) -> {err.name}\n")
                    else:
                        try:
                            tmp_log.unlink()
                        except Exception:
                            pass
                state["done"] += 1
                d = state["done"]
            elapsed = time.time() - t0
            rate = (d - base) / elapsed if elapsed > 0 else 0
            eta = (total - d) / rate if rate > 0 else 0
            self.progress(d, total, f"docking  {d}/{total}   ETA {int(eta // 60)}m{int(eta % 60):02d}s")

        with ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
            list(ex.map(one, todo))
        if self.cancel.is_set():
            return False
        if state["failed"]:
            self.log(f"[WARN] {state['failed']} docking job(s) failed; they will be retried on the next run.\n")
        self.log("Docking finished.\n")
        return state["failed"] < len(todo)

    # ---- analysis stages
    def embedded_analysis(self, project, python, script_dir, top_n, rec_dir=None):
        # `project` here is the OUTPUT root: the scripts write to ./results
        sh = Path(script_dir) / "vina_pipeline.sh"
        if not sh.exists():
            self.log(f"[ERROR] {sh} not found (set the pipeline folder in Setup).\n")
            return False
        body, warn = extract_embedded_python(sh.read_text(encoding="utf-8", errors="replace"))
        if warn:
            self.log("[WARN] The embedded script now contains shell variables ($ or backticks); "
                     "the GUI cannot expand them. Run vina_pipeline.sh directly for this version.\n")
        if rec_dir:  # the script reads inputs relative to cwd; point it at the real receptor folder
            body, n = re.subn(r'Path\(\s*"receptors"\s*\)', f"Path({str(rec_dir)!r})", body)
            self.log(f"Receptor folder for complex building: {rec_dir}  ({n} reference(s) redirected)\n")
        (Path(project) / "results" / "summary" / "figures").mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile("w", suffix="_vina_analysis.py", delete=False, encoding="utf-8") as tf:
            tf.write(body)
            tmp = tf.name
        try:
            rc = self.run_process([python, "-u", tmp], project, {"TOP_N_ANALYSIS": str(top_n)})
        finally:
            try:
                os.unlink(tmp)
            except Exception:
                pass
        return rc == 0

    def integrated_ranking(self, project, python, script_dir, top_n):  # project = output root
        script = Path(script_dir) / "analysis_pipeline.py"
        if not script.exists():
            self.log(f"[ERROR] {script} not found.\n")
            return False
        return self.run_process([python, "-u", str(script), str(top_n)], project) == 0

    def gnina(self, project, python, script_dir, receptor, gnina_exe, vina_cut, cnn_cut, timeout, rec_dir=None):
        script = Path(script_dir) / "final_parallel_screener_stable.py"
        if not script.exists():
            self.log(f"[ERROR] {script} not found.\n")
            return False
        src = script.read_text(encoding="utf-8", errors="replace")
        subs = {
            r"^LOCAL_GNINA\s*=.*$": f'LOCAL_GNINA = {gnina_exe!r}',
            r"^TIMEOUT_SECONDS\s*=.*$": f"TIMEOUT_SECONDS = {int(timeout)}",
            r"^VINA_CUTOFF\s*=.*$": f"VINA_CUTOFF = {float(vina_cut)}",
            r"^CNN_CUTOFF\s*=.*$": f"CNN_CUTOFF = {float(cnn_cut)}",
        }
        if rec_dir:
            src = src.replace('os.path.join("receptors"', f"os.path.join({str(rec_dir)!r}")
        for pat, rep in subs.items():
            src = re.sub(pat, rep, src, flags=re.M)
        with tempfile.NamedTemporaryFile("w", suffix="_gnina_screen.py", delete=False, encoding="utf-8") as tf:
            tf.write(src)
            tmp = tf.name
        try:
            rc = self.run_process([python, "-u", tmp], project, stdin_text=receptor + "\n")
        finally:
            try:
                os.unlink(tmp)
            except Exception:
                pass
        return rc == 0

    def ligand_prep(self, project, python, script_dir):
        script = Path(script_dir) / "Convert_ligand_files" / "ligand_prepare_advanced.py"
        if not script.exists():
            self.log(f"[ERROR] {script} not found.\n")
            return False
        return self.run_process([python, "-u", str(script)], project, stdin_text="yes\n") == 0


# =============================================================================
# GUI
# =============================================================================
DEFAULTS = {
    "project": str(Path.cwd()),
    "out_dir": "",
    "script_dir": str(APP_DIR),
    "lig_dir": "ligands",
    "rec_dir": "receptors",
    "cfg_dir": "config",
    "top_n": "20",
    "jobs": str(max(1, (os.cpu_count() or 2) - 2)),
    "vina": "",
    "python": sys.executable,
    "do_dock": True,
    "do_analysis": True,
    "do_ranking": True,
    "gnina_exe": "",
    "gnina_receptor": "",
    "vina_cut": "-7.0",
    "cnn_cut": "0.9",
    "gnina_timeout": "60",
}


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(APP_NAME)
        self.geometry("1180x820")
        self.minsize(980, 680)
        self.q = queue.Queue()
        self.runner = Runner(self.q)
        self.vars = {}
        self._load_settings()
        self._build()
        self.after(100, self._pump)
        self.protocol("WM_DELETE_WINDOW", self._close)
        self.refresh_scan()

    # ------------------------------------------------------------------ settings
    def _load_settings(self):
        data = {}
        try:
            data = json.loads(SETTINGS_FILE.read_text())
        except Exception:
            pass
        for k, d in DEFAULTS.items():
            v = data.get(k, d)
            self.vars[k] = tk.BooleanVar(value=v) if isinstance(d, bool) else tk.StringVar(value=str(v))
        if not Path(self.vars["script_dir"].get(), "vina_pipeline.sh").exists():
            self.vars["script_dir"].set(str(APP_DIR))

    def _save_settings(self):
        out = {}
        for k, v in self.vars.items():
            out[k] = v.get()
        try:
            SETTINGS_FILE.write_text(json.dumps(out, indent=2))
        except Exception:
            pass

    def _close(self):
        if self.runner.running and not messagebox.askyesno(APP_NAME, "A run is in progress. Stop it and quit?"):
            return
        self.runner.stop()
        self._save_settings()
        self.destroy()

    # ------------------------------------------------------------------ layout
    def _build(self):
        style = ttk.Style(self)
        try:
            style.theme_use("clam")
        except Exception:
            pass
        style.configure("Title.TLabel", font=("TkDefaultFont", 13, "bold"))
        style.configure("Hint.TLabel", foreground="#555555")
        style.configure("Run.TButton", font=("TkDefaultFont", 10, "bold"))

        paned = ttk.PanedWindow(self, orient="vertical")
        paned.pack(fill="both", expand=True)

        top = ttk.Frame(paned)
        paned.add(top, weight=3)
        self.nb = ttk.Notebook(top)
        self.nb.pack(fill="both", expand=True, padx=6, pady=(6, 0))

        self._tab_setup()
        self._tab_run()
        self._tab_configs()
        self._tab_ligprep()
        self._tab_gnina()
        self._tab_results()

        bottom = ttk.Frame(paned)
        paned.add(bottom, weight=2)
        bar = ttk.Frame(bottom)
        bar.pack(fill="x", padx=6, pady=(6, 2))
        self.pbar = ttk.Progressbar(bar, mode="determinate", maximum=100)
        self.pbar.pack(side="left", fill="x", expand=True)
        self.status = tk.StringVar(value="Idle")
        ttk.Label(bar, textvariable=self.status, width=44, anchor="w").pack(side="left", padx=8)
        self.btn_stop = ttk.Button(bar, text="■ Stop", command=self.runner.stop, state="disabled")
        self.btn_stop.pack(side="left")
        ttk.Button(bar, text="Clear log", command=lambda: self.log_text.delete("1.0", "end")).pack(side="left", padx=(6, 0))

        lf = ttk.Frame(bottom)
        lf.pack(fill="both", expand=True, padx=6, pady=(0, 6))
        self.log_text = tk.Text(lf, height=10, wrap="none", bg="#101418", fg="#d7dde4",
                                insertbackground="#d7dde4", font=("Courier", 9))
        ys = ttk.Scrollbar(lf, orient="vertical", command=self.log_text.yview)
        xs = ttk.Scrollbar(lf, orient="horizontal", command=self.log_text.xview)
        self.log_text.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        ys.pack(side="right", fill="y")
        xs.pack(side="bottom", fill="x")
        self.log_text.pack(fill="both", expand=True)
        self.log_text.tag_configure("err", foreground="#ff7b72")
        self.log_text.tag_configure("warn", foreground="#e3b341")
        self.log_text.tag_configure("ok", foreground="#56d364")
        self.log_text.tag_configure("cmd", foreground="#79c0ff")

    # ---- small widget helpers
    def _path_row(self, parent, row, label, key, is_dir=True, hint=None, on_change=None):
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", padx=(0, 8), pady=3)
        e = ttk.Entry(parent, textvariable=self.vars[key])
        e.grid(row=row, column=1, sticky="ew", pady=3)
        if on_change:
            e.bind("<FocusOut>", lambda _e: on_change())
            e.bind("<Return>", lambda _e: on_change())

        def browse():
            start = str(resolve(self.vars["project"].get(), self.vars[key].get() or "."))
            p = filedialog.askdirectory(initialdir=start) if is_dir else filedialog.askopenfilename(initialdir=start)
            if p:
                if key in ("lig_dir", "rec_dir", "cfg_dir"):
                    try:
                        p = os.path.relpath(p, self.vars["project"].get()) if not os.path.relpath(
                            p, self.vars["project"].get()).startswith("..") else p
                    except ValueError:
                        pass
                self.vars[key].set(p)
                if on_change:
                    on_change()
        ttk.Button(parent, text="Browse…", command=browse).grid(row=row, column=2, padx=(6, 0), pady=3)
        if hint:
            ttk.Label(parent, text=hint, style="Hint.TLabel").grid(row=row, column=3, sticky="w", padx=8)

    # ------------------------------------------------------------------ tabs
    def _tab_setup(self):
        f = ttk.Frame(self.nb, padding=12)
        self.nb.add(f, text="1  Setup")
        f.columnconfigure(1, weight=1)
        ttk.Label(f, text="Project & inputs", style="Title.TLabel").grid(row=0, column=0, columnspan=4, sticky="w", pady=(0, 6))
        self._path_row(f, 1, "Project folder", "project", hint="results/ is created here", on_change=self.refresh_scan)
        self._path_row(f, 2, "Pipeline folder", "script_dir", hint="has vina_pipeline.sh", on_change=self.refresh_scan)
        self._path_row(f, 3, "Ligand folder", "lig_dir", hint="*.pdbqt", on_change=self.refresh_scan)
        self._path_row(f, 4, "Receptor folder", "rec_dir", hint="*.pdbqt", on_change=self.refresh_scan)
        self._path_row(f, 5, "Config folder", "cfg_dir", hint="<receptor>_config.txt", on_change=self.refresh_scan)
        self._path_row(f, 6, "Output folder", "out_dir", hint="results/ is created inside it; blank = project folder", on_change=self.refresh_scan)

        ttk.Separator(f).grid(row=7, column=0, columnspan=4, sticky="ew", pady=6)
        ttk.Label(f, text="Executables", style="Title.TLabel").grid(row=8, column=0, columnspan=4, sticky="w", pady=(0, 6))
        self._path_row(f, 9, "Vina executable", "vina", is_dir=False, hint="blank = auto-detect on PATH")
        self._path_row(f, 10, "Python interpreter", "python", is_dir=False, hint="must have the pipeline packages")

        ttk.Separator(f).grid(row=11, column=0, columnspan=4, sticky="ew", pady=10)
        ttk.Label(f, text="Detected inputs", style="Title.TLabel").grid(row=12, column=0, columnspan=4, sticky="w")
        self.scan_lbl = ttk.Label(f, text="", style="Hint.TLabel")
        self.scan_lbl.grid(row=13, column=0, columnspan=4, sticky="w", pady=(2, 4))
        cols = ("receptor", "config", "docked")
        self.scan_tree = ttk.Treeview(f, columns=cols, show="headings", height=6)
        for c, w in zip(cols, (240, 160, 200)):
            self.scan_tree.heading(c, text=c.capitalize())
            self.scan_tree.column(c, width=w, anchor="w")
        self.scan_tree.grid(row=14, column=0, columnspan=4, sticky="nsew")
        f.rowconfigure(14, weight=1)
        bf = ttk.Frame(f)
        bf.grid(row=15, column=0, columnspan=4, sticky="w", pady=(8, 0))
        ttk.Button(bf, text="Rescan", command=self.refresh_scan).pack(side="left")
        ttk.Button(bf, text="Check environment", command=self.check_env).pack(side="left", padx=6)
        ttk.Button(bf, text="Open project folder", command=lambda: open_path(self.vars["project"].get())).pack(side="left")

    def _tab_run(self):
        f = ttk.Frame(self.nb, padding=12)
        self.nb.add(f, text="2  Run pipeline")
        ttk.Label(f, text="Docking + analysis", style="Title.TLabel").grid(row=0, column=0, columnspan=3, sticky="w", pady=(0, 8))

        opts = ttk.LabelFrame(f, text="Parameters", padding=10)
        opts.grid(row=1, column=0, sticky="nw")
        ttk.Label(opts, text="Top-N compounds for heatmaps / poses").grid(row=0, column=0, sticky="w", pady=3)
        ttk.Spinbox(opts, from_=1, to=100000, width=8, textvariable=self.vars["top_n"]).grid(row=0, column=1, padx=8)
        ttk.Label(opts, text="Parallel docking jobs (1 CPU each)").grid(row=1, column=0, sticky="w", pady=3)
        ttk.Spinbox(opts, from_=1, to=max(1, os.cpu_count() or 1), width=8, textvariable=self.vars["jobs"]).grid(row=1, column=1, padx=8)
        ttk.Label(opts, text=f"this machine has {os.cpu_count()} CPUs; script default = CPUs − 2",
                  style="Hint.TLabel").grid(row=2, column=0, columnspan=2, sticky="w")

        st = ttk.LabelFrame(f, text="Stages", padding=10)
        st.grid(row=1, column=1, sticky="nw", padx=16)
        ttk.Checkbutton(st, text="Dock all ligands × receptors (resume-safe)", variable=self.vars["do_dock"]).pack(anchor="w", pady=2)
        ttk.Checkbutton(st, text="Analysis: scores, Z, Borda, heatmaps, PCA/UMAP/t-SNE, PLIP, ProLIF, report text",
                        variable=self.vars["do_analysis"]).pack(anchor="w", pady=2)
        ttk.Checkbutton(st, text="Integrated ranking: docking + interactions + stability → tiers, Excel, PDF",
                        variable=self.vars["do_ranking"]).pack(anchor="w", pady=2)

        bf = ttk.Frame(f)
        bf.grid(row=2, column=0, columnspan=3, sticky="w", pady=16)
        self.btn_run = ttk.Button(bf, text="▶  Run selected stages", style="Run.TButton", command=self.run_pipeline)
        self.btn_run.pack(side="left")
        ttk.Button(bf, text="Open results folder", command=self.open_results).pack(side="left", padx=8)

        note = ("Docking is resume-safe: a ligand/receptor pair counts as done only when its Vina log is complete,\n"
                "so you can stop at any time and continue later. Failed jobs are written to <ligand>_error.txt\n"
                "and retried next run. Receptors without a <receptor>_config.txt are skipped (see Configs tab).")
        ttk.Label(f, text=note, style="Hint.TLabel", justify="left").grid(row=3, column=0, columnspan=3, sticky="w")
        self.run_buttons = [self.btn_run]

    def _tab_configs(self):
        f = ttk.Frame(self.nb, padding=12)
        self.nb.add(f, text="3  Configs (grid box)")
        ttk.Label(f, text="Vina config editor", style="Title.TLabel").grid(row=0, column=0, columnspan=4, sticky="w", pady=(0, 8))
        ttk.Label(f, text="Receptor").grid(row=1, column=0, sticky="w")
        self.cfg_rec = tk.StringVar()
        self.cfg_combo = ttk.Combobox(f, textvariable=self.cfg_rec, state="readonly", width=30)
        self.cfg_combo.grid(row=1, column=1, sticky="w", padx=8)
        self.cfg_combo.bind("<<ComboboxSelected>>", lambda _e: self.load_cfg())
        self.cfg_path_lbl = ttk.Label(f, text="", style="Hint.TLabel")
        self.cfg_path_lbl.grid(row=1, column=2, columnspan=2, sticky="w")

        self.cfg_vars = {k: tk.StringVar() for k in
                         ("exhaustiveness", "num_modes", "center_x", "center_y", "center_z",
                          "size_x", "size_y", "size_z")}
        defaults = {"exhaustiveness": "8", "num_modes": "9", "center_x": "0", "center_y": "0", "center_z": "0",
                    "size_x": "20", "size_y": "20", "size_z": "20"}
        self.cfg_defaults = defaults
        grid = ttk.LabelFrame(f, text="Search space and effort", padding=10)
        grid.grid(row=2, column=0, columnspan=4, sticky="w", pady=12)
        r = 0
        for key in ("exhaustiveness", "num_modes"):
            ttk.Label(grid, text=key).grid(row=r, column=0, sticky="w", pady=3)
            ttk.Entry(grid, textvariable=self.cfg_vars[key], width=14).grid(row=r, column=1, padx=8)
            r += 1
        for axis_i, axis in enumerate("xyz"):
            ttk.Label(grid, text=f"center_{axis}").grid(row=r + axis_i, column=0, sticky="w", pady=3)
            ttk.Entry(grid, textvariable=self.cfg_vars[f"center_{axis}"], width=14).grid(row=r + axis_i, column=1, padx=8)
            ttk.Label(grid, text=f"size_{axis}").grid(row=r + axis_i, column=2, sticky="w", padx=(20, 0))
            ttk.Entry(grid, textvariable=self.cfg_vars[f"size_{axis}"], width=14).grid(row=r + axis_i, column=3, padx=8)
        bf = ttk.Frame(f)
        bf.grid(row=3, column=0, columnspan=4, sticky="w")
        ttk.Button(bf, text="Save config", command=self.save_cfg).pack(side="left")
        ttk.Button(bf, text="Copy these values to all receptors…", command=self.copy_cfg_all).pack(side="left", padx=8)
        ttk.Label(f, text="Other keys in the file (receptor, cpu, …) are preserved. A new file is created if none exists.",
                  style="Hint.TLabel").grid(row=4, column=0, columnspan=4, sticky="w", pady=8)

    def _tab_ligprep(self):
        f = ttk.Frame(self.nb, padding=12)
        self.nb.add(f, text="4  Ligand prep")
        ttk.Label(f, text="Ligand preparation (SDF / MOL2 / PDB / SMILES → PDBQT)", style="Title.TLabel").grid(row=0, column=0, sticky="w", pady=(0, 8))
        txt = ("Runs Convert_ligand_files/ligand_prepare_advanced.py inside the project folder.\n"
               "Input files are read from  <project>/input/  and PDBQT ligands are written to  <project>/ligands/.\n"
               "RDKit conformers → MMFF94 minimisation → Meeko PDBQT, in parallel.")
        ttk.Label(f, text=txt, style="Hint.TLabel", justify="left").grid(row=1, column=0, sticky="w")
        bf = ttk.Frame(f)
        bf.grid(row=2, column=0, sticky="w", pady=14)
        ttk.Button(bf, text="Add input files…", command=self.add_prep_inputs).pack(side="left")
        ttk.Button(bf, text="Open input folder", command=lambda: self._open_sub("input")).pack(side="left", padx=8)
        self.btn_prep = ttk.Button(bf, text="▶  Prepare ligands", style="Run.TButton", command=self.run_ligprep)
        self.btn_prep.pack(side="left", padx=8)
        ttk.Button(bf, text="Open ligands folder", command=lambda: self._open_sub("ligands")).pack(side="left")
        self.prep_lbl = ttk.Label(f, text="", style="Hint.TLabel")
        self.prep_lbl.grid(row=3, column=0, sticky="w")
        self.run_buttons.append(self.btn_prep)

    def _tab_gnina(self):
        f = ttk.Frame(self.nb, padding=12)
        self.nb.add(f, text="5  Gnina rescoring")
        f.columnconfigure(1, weight=1)
        ttk.Label(f, text="Gnina CNN rescoring of docked poses (optional)", style="Title.TLabel").grid(row=0, column=0, columnspan=4, sticky="w", pady=(0, 8))
        ttk.Label(f, text="Receptor").grid(row=1, column=0, sticky="w")
        self.gn_combo = ttk.Combobox(f, textvariable=self.vars["gnina_receptor"], width=30)
        self.gn_combo.grid(row=1, column=1, sticky="w", padx=8, pady=3)
        self._path_row(f, 2, "Gnina executable", "gnina_exe", is_dir=False, hint="blank = ./gnina in project, then PATH")
        ttk.Label(f, text="Vina cutoff (kcal/mol)").grid(row=3, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.vars["vina_cut"], width=10).grid(row=3, column=1, sticky="w", padx=8, pady=3)
        ttk.Label(f, text="CNN score cutoff").grid(row=4, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.vars["cnn_cut"], width=10).grid(row=4, column=1, sticky="w", padx=8, pady=3)
        ttk.Label(f, text="Timeout per ligand (s)").grid(row=5, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.vars["gnina_timeout"], width=10).grid(row=5, column=1, sticky="w", padx=8, pady=3)
        self.btn_gnina = ttk.Button(f, text="▶  Run gnina rescoring", style="Run.TButton", command=self.run_gnina)
        self.btn_gnina.grid(row=6, column=0, columnspan=2, sticky="w", pady=14)
        ttk.Label(f, text="Needs results/docking/<receptor>/ from stage 2. Outputs go to results/ml_results/<receptor>/.",
                  style="Hint.TLabel").grid(row=7, column=0, columnspan=4, sticky="w")
        self.run_buttons.append(self.btn_gnina)

    def _tab_results(self):
        f = ttk.Frame(self.nb, padding=6)
        self.nb.add(f, text="6  Results")
        pw = ttk.PanedWindow(f, orient="horizontal")
        pw.pack(fill="both", expand=True)
        left = ttk.Frame(pw)
        pw.add(left, weight=1)
        bf = ttk.Frame(left)
        bf.pack(fill="x")
        ttk.Button(bf, text="Refresh", command=self.refresh_results).pack(side="left")
        ttk.Button(bf, text="Open externally", command=self.open_selected).pack(side="left", padx=4)
        self.res_tree = ttk.Treeview(left, show="tree", selectmode="browse")
        sy = ttk.Scrollbar(left, orient="vertical", command=self.res_tree.yview)
        self.res_tree.configure(yscrollcommand=sy.set)
        sy.pack(side="right", fill="y")
        self.res_tree.pack(fill="both", expand=True, pady=(4, 0))
        self.res_tree.bind("<<TreeviewSelect>>", self.preview_selected)
        self.res_tree.bind("<Double-1>", lambda _e: self.open_selected())
        self.res_paths = {}

        right = ttk.Frame(pw)
        pw.add(right, weight=3)
        self.prev_title = ttk.Label(right, text="Select a file", style="Title.TLabel")
        self.prev_title.pack(anchor="w")
        self.prev_host = ttk.Frame(right)
        self.prev_host.pack(fill="both", expand=True)
        self._photo = None

    # ------------------------------------------------------------------ setup actions
    def out_root(self):
        """Folder that contains results/ (Output folder, or the project folder when blank)."""
        o = self.vars["out_dir"].get().strip()
        return resolve(self.vars["project"].get(), o) if o else Path(self.vars["project"].get())

    def refresh_scan(self):
        v = {k: self.vars[k].get() for k in ("project", "lig_dir", "rec_dir", "cfg_dir")}
        ligs, recs, rows = scan_project(v["project"], v["lig_dir"], v["rec_dir"], v["cfg_dir"], self.out_root())
        for i in self.scan_tree.get_children():
            self.scan_tree.delete(i)
        for r in rows:
            self.scan_tree.insert("", "end", values=(
                r["receptor"], "✓ found" if r["has_cfg"] else "✗ missing", f"{r['docked']} / {r['total']} ligands"))
        self.scan_lbl.configure(text=f"{len(ligs)} ligand(s), {len(recs)} receptor(s); "
                                     f"{sum(1 for r in rows if r['has_cfg'])} with config.")
        names = [r["receptor"] for r in rows]
        self.cfg_combo["values"] = names
        self.gn_combo["values"] = names
        if names and self.cfg_rec.get() not in names:
            self.cfg_rec.set(names[0])
            self.load_cfg()
        self._update_prep_label()
        if hasattr(self, "res_tree"):
            self.refresh_results()

    def check_env(self):
        lines = []
        vina = find_exe("vina", self.vars["vina"].get())
        lines.append(("vina (docking engine)", vina))
        lines.append(("plip (interaction profiling)", shutil.which("plip")))
        lines.append(("obabel (Open Babel)", shutil.which("obabel")))
        lines.append(("gnina (optional)", find_exe("gnina", self.vars["gnina_exe"].get()) or
                      (str(Path(self.vars["project"].get()) / "gnina") if (Path(self.vars["project"].get()) / "gnina").exists() else None)))
        py = self.vars["python"].get()
        probe = ("import importlib.util as u,json;mods=['pandas','numpy','scipy','sklearn','matplotlib','seaborn',"
                 "'plotly','umap','skbio','rdkit','MDAnalysis','prolif','openpyxl','reportlab','meeko','lxml'];"
                 "print(json.dumps({m:bool(u.find_spec(m)) for m in mods}))")
        have = {}
        try:
            out = subprocess.run([py, "-c", probe], capture_output=True, text=True, timeout=60).stdout.strip().splitlines()
            have = json.loads(out[-1])
        except Exception as e:
            lines.append((f"python interpreter {py}", None))
            self._log_line(f"[env] could not probe python: {e}\n", "warn")
        self._log_line("\n=== Environment check ===\n", "cmd")
        for name, path in lines:
            self._log_line(f"  {'OK ' if path else 'MISSING'}  {name}  {path or ''}\n", "ok" if path else "warn")
        for m, ok in have.items():
            self._log_line(f"  {'OK ' if ok else 'MISSING'}  python module {m}\n", "ok" if ok else "warn")
        sh = Path(self.vars["script_dir"].get())
        for fn in ("vina_pipeline.sh", "analysis_pipeline.py", "final_parallel_screener_stable.py",
                   "Convert_ligand_files/ligand_prepare_advanced.py"):
            ok = (sh / fn).exists()
            self._log_line(f"  {'OK ' if ok else 'MISSING'}  {fn}\n", "ok" if ok else "warn")
        self._log_line("Note: GNU parallel is no longer needed - the GUI docks natively.\n")

    # ------------------------------------------------------------------ configs
    def _cfg_path(self):
        name = self.cfg_rec.get()
        return resolve(self.vars["project"].get(), self.vars["cfg_dir"].get()) / f"{name}_config.txt" if name else None

    def load_cfg(self):
        p = self._cfg_path()
        if not p:
            return
        vals, _ = read_config(p)
        for k, var in self.cfg_vars.items():
            var.set(vals.get(k, self.cfg_defaults[k]))
        self.cfg_path_lbl.configure(text=(str(p) if p.exists() else f"{p}  (will be created)"))

    def _cfg_values(self):
        out = {}
        for k, v in self.cfg_vars.items():
            s = v.get().strip()
            try:
                float(s)
            except ValueError:
                raise ValueError(f"{k} must be a number (got '{s}')")
            out[k] = s
        return out

    def save_cfg(self):
        p = self._cfg_path()
        if not p:
            return
        try:
            vals = self._cfg_values()
        except ValueError as e:
            messagebox.showerror(APP_NAME, str(e))
            return
        if not p.exists():
            vals = {"receptor": f"{self.cfg_rec.get()}.pdbqt", **vals}
        write_config(p, vals)
        self.cfg_path_lbl.configure(text=str(p))
        self._log_line(f"[config] saved {p}\n", "ok")
        self.refresh_scan()

    def copy_cfg_all(self):
        try:
            vals = self._cfg_values()
        except ValueError as e:
            messagebox.showerror(APP_NAME, str(e))
            return
        names = list(self.cfg_combo["values"])
        if not messagebox.askyesno(APP_NAME, f"Write these grid/effort values to {len(names)} receptor config file(s)?\n"
                                             "Existing files keep their other keys."):
            return
        for n in names:
            p = resolve(self.vars["project"].get(), self.vars["cfg_dir"].get()) / f"{n}_config.txt"
            v = dict(vals)
            if not p.exists():
                v = {"receptor": f"{n}.pdbqt", **v}
            write_config(p, v)
        self._log_line(f"[config] wrote {len(names)} config file(s)\n", "ok")
        self.refresh_scan()

    # ------------------------------------------------------------------ ligand prep
    def _open_sub(self, sub):
        p = Path(self.vars["project"].get()) / sub
        p.mkdir(parents=True, exist_ok=True)
        open_path(p)

    def add_prep_inputs(self):
        files = filedialog.askopenfilenames(title="Ligand files",
                                            filetypes=[("Ligand files", "*.sdf *.mol *.mol2 *.pdb *.smi *.smiles *.txt *.csv"), ("All", "*.*")])
        if not files:
            return
        d = Path(self.vars["project"].get()) / "input"
        d.mkdir(parents=True, exist_ok=True)
        for f in files:
            shutil.copy2(f, d / Path(f).name)
        self._log_line(f"[ligand prep] copied {len(files)} file(s) to {d}\n", "ok")
        self._update_prep_label()

    def _update_prep_label(self):
        d = Path(self.vars["project"].get()) / "input"
        n = len(list(d.iterdir())) if d.exists() else 0
        self.prep_lbl.configure(text=f"{n} file(s) in {d}")

    # ------------------------------------------------------------------ run actions
    def _check_ready(self, need_vina=False):
        proj = Path(self.vars["project"].get())
        if not proj.is_dir():
            messagebox.showerror(APP_NAME, f"Project folder does not exist:\n{proj}")
            return False
        try:
            int(self.vars["top_n"].get())
            int(self.vars["jobs"].get())
        except ValueError:
            messagebox.showerror(APP_NAME, "Top-N and Parallel jobs must be whole numbers.")
            return False
        if need_vina and not find_exe("vina", self.vars["vina"].get()):
            messagebox.showerror(APP_NAME, "AutoDock Vina executable not found.\n"
                                           "Install it (conda install -c conda-forge vina) or set its path in Setup.")
            return False
        return True

    def run_pipeline(self):
        v = self.vars
        if not (v["do_dock"].get() or v["do_analysis"].get() or v["do_ranking"].get()):
            messagebox.showinfo(APP_NAME, "Tick at least one stage.")
            return
        if not self._check_ready(need_vina=v["do_dock"].get()):
            return
        project, py, sd = v["project"].get(), v["python"].get(), v["script_dir"].get()
        top_n, jobs = int(v["top_n"].get()), int(v["jobs"].get())
        out = self.out_root()
        out.mkdir(parents=True, exist_ok=True)
        vina = find_exe("vina", v["vina"].get())
        # Read every Tk variable here, on the main thread: Tk must not be touched from the worker.
        lig_dir, rec_dir, cfg_dir = v["lig_dir"].get(), v["rec_dir"].get(), v["cfg_dir"].get()
        rec_abs = str(resolve(project, rec_dir))
        stages = []
        if v["do_dock"].get():
            stages.append(("Docking", lambda: self.runner.dock_all(
                project, vina, lig_dir, rec_dir, cfg_dir, jobs, out)))
        if v["do_analysis"].get():
            stages.append(("Analysis (vina_pipeline.sh embedded code)", lambda: self.runner.embedded_analysis(out, py, sd, top_n, rec_abs)))
        if v["do_ranking"].get():
            stages.append(("Integrated ranking (analysis_pipeline.py)", lambda: self.runner.integrated_ranking(out, py, sd, top_n)))
        self._save_settings()
        self._start(stages, "Vina pipeline")

    def open_results(self):
        p = self.out_root() / "results"
        p.mkdir(parents=True, exist_ok=True)
        open_path(p)

    def run_ligprep(self):
        if not self._check_ready():
            return
        project, py, sd = self.vars["project"].get(), self.vars["python"].get(), self.vars["script_dir"].get()
        (Path(project) / "input").mkdir(exist_ok=True)
        if not any((Path(project) / "input").iterdir()):
            messagebox.showinfo(APP_NAME, "The input/ folder is empty. Use 'Add input files…' first.")
            return
        self._save_settings()
        self._start([("Ligand preparation", lambda: self.runner.ligand_prep(project, py, sd))], "Ligand preparation")

    def run_gnina(self):
        v = self.vars
        rec = v["gnina_receptor"].get().strip()
        if not rec:
            messagebox.showinfo(APP_NAME, "Choose a receptor.")
            return
        if not self._check_ready():
            return
        project = v["project"].get()
        exe = v["gnina_exe"].get().strip() or (str(Path(project) / "gnina") if (Path(project) / "gnina").exists() else (shutil.which("gnina") or ""))
        if not exe:
            messagebox.showerror(APP_NAME, "gnina executable not found. Set its path above.")
            return
        if not (self.out_root() / "results" / "docking" / rec).is_dir():
            messagebox.showerror(APP_NAME, f"No results/docking/{rec}/ folder yet - dock first.")
            return
        if not (resolve(project, v["rec_dir"].get()) / f"{rec}.pdbqt").exists():
            messagebox.showerror(APP_NAME, f"Receptor file {rec}.pdbqt not found in the receptor folder.")
            return
        try:
            vc, cc, to = float(v["vina_cut"].get()), float(v["cnn_cut"].get()), int(v["gnina_timeout"].get())
        except ValueError:
            messagebox.showerror(APP_NAME, "Cutoffs and timeout must be numbers.")
            return
        self._save_settings()
        py, sd = v["python"].get(), v["script_dir"].get()
        out = self.out_root()
        rdir = str(resolve(project, v["rec_dir"].get()))
        self._start([("Gnina rescoring", lambda: self.runner.gnina(out, py, sd, rec, exe, vc, cc, to, rdir))], "Gnina rescoring")

    def _start(self, stages, title):
        if not self.runner.start(stages, title):
            messagebox.showinfo(APP_NAME, "A run is already in progress.")
            return
        for b in self.run_buttons:
            b.configure(state="disabled")
        self.btn_stop.configure(state="normal")
        self.pbar.configure(mode="indeterminate")
        self.pbar.start(12)
        self.status.set("Running…")

    # ------------------------------------------------------------------ results viewer
    def refresh_results(self):
        root = self.out_root() / "results"
        self.res_tree.delete(*self.res_tree.get_children())
        self.res_paths = {}
        if not root.exists():
            self.res_tree.insert("", "end", text="(no results yet)")
            return

        def add(parent, path, depth=0):
            try:
                kids = sorted(path.iterdir(), key=lambda p: (not p.is_dir(), p.name.lower()))
            except OSError:
                return
            for k in kids:
                if k.is_dir() and k.name == "docking":
                    iid = self.res_tree.insert(parent, "end", text="docking/  (per-receptor logs & poses)")
                    self.res_paths[iid] = k
                    continue
                if k.name.startswith("."):
                    continue
                iid = self.res_tree.insert(parent, "end", text=k.name + ("/" if k.is_dir() else ""), open=depth < 2)
                self.res_paths[iid] = k
                if k.is_dir() and depth < 4:
                    add(iid, k, depth + 1)
        add("", root)

    def _clear_prev(self):
        for w in self.prev_host.winfo_children():
            w.destroy()
        self._photo = None

    def preview_selected(self, _e=None):
        sel = self.res_tree.selection()
        if not sel or sel[0] not in self.res_paths:
            return
        p = self.res_paths[sel[0]]
        self._clear_prev()
        self.prev_title.configure(text=p.name)
        if p.is_dir():
            ttk.Label(self.prev_host, text=f"{len(list(p.iterdir()))} item(s). Double-click to open in your file manager.").pack(anchor="w")
            return
        ext = p.suffix.lower()
        if ext in (".png", ".gif", ".ppm", ".pgm"):
            self._show_image(p)
        elif ext in (".csv", ".tsv"):
            self._show_csv(p)
        elif ext in (".txt", ".log", ".md", ".xml", ".json"):
            self._show_text(p)
        else:
            ttk.Label(self.prev_host, text="No inline preview for this type. Double-click to open externally.").pack(anchor="w")

    def _show_image(self, p):
        host = self.prev_host
        host.update_idletasks()
        maxw, maxh = max(400, host.winfo_width() - 10), max(300, host.winfo_height() - 10)
        try:
            try:
                from PIL import Image, ImageTk  # optional
                im = Image.open(p)
                im.thumbnail((maxw, maxh))
                self._photo = ImageTk.PhotoImage(im)
            except ImportError:
                img = tk.PhotoImage(file=str(p))
                f = max(1, int(max(img.width() / maxw, img.height() / maxh)) + (0 if img.width() <= maxw and img.height() <= maxh else 1))
                self._photo = img.subsample(f, f) if f > 1 else img
            ttk.Label(host, image=self._photo).pack(anchor="center", expand=True)
        except Exception as e:
            ttk.Label(host, text=f"Cannot preview image: {e}").pack(anchor="w")

    def _show_text(self, p):
        t = tk.Text(self.prev_host, wrap="word", font=("Courier", 9))
        ys = ttk.Scrollbar(self.prev_host, command=t.yview)
        t.configure(yscrollcommand=ys.set)
        ys.pack(side="right", fill="y")
        t.pack(fill="both", expand=True)
        try:
            data = p.read_text(errors="replace")
            t.insert("1.0", data[:200000] + ("\n… (truncated)" if len(data) > 200000 else ""))
        except Exception as e:
            t.insert("1.0", str(e))
        t.configure(state="disabled")

    def _show_csv(self, p):
        try:
            with open(p, newline="", encoding="utf-8", errors="replace") as fh:
                rows = []
                dialect = csv.excel_tab if p.suffix.lower() == ".tsv" else csv.excel
                for i, r in enumerate(csv.reader(fh, dialect)):
                    rows.append(r)
                    if i >= 2000:
                        break
        except Exception as e:
            ttk.Label(self.prev_host, text=str(e)).pack()
            return
        if not rows:
            ttk.Label(self.prev_host, text="(empty file)").pack()
            return
        head, body = rows[0], rows[1:]
        tree = ttk.Treeview(self.prev_host, columns=list(range(len(head))), show="headings")
        for i, h in enumerate(head):
            tree.heading(i, text=h)
            tree.column(i, width=max(70, min(220, 9 * len(h) + 20)), anchor="w")
        for r in body:
            tree.insert("", "end", values=r[: len(head)])
        ys = ttk.Scrollbar(self.prev_host, command=tree.yview)
        xs = ttk.Scrollbar(self.prev_host, orient="horizontal", command=tree.xview)
        tree.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        ys.pack(side="right", fill="y")
        xs.pack(side="bottom", fill="x")
        tree.pack(fill="both", expand=True)
        self.prev_title.configure(text=f"{p.name}   ({len(body)} rows{'+' if len(rows) > 2000 else ''})")

    def open_selected(self):
        sel = self.res_tree.selection()
        if sel and sel[0] in self.res_paths:
            open_path(self.res_paths[sel[0]])

    # ------------------------------------------------------------------ log / queue
    def _log_line(self, text, tag=None):
        if tag is None:
            if text.startswith("$ "):
                tag = "cmd"
            elif re.search(r"\[(ERROR|FAIL)\]|Traceback|Error:", text):
                tag = "err"
            elif "[WARN" in text or "Warning" in text:
                tag = "warn"
            elif "[SUCCESS]" in text or "FINISHED" in text:
                tag = "ok"
        self.log_text.insert("end", text, tag) if tag else self.log_text.insert("end", text)
        n = int(self.log_text.index("end-1c").split(".")[0])
        if n > 20000:
            self.log_text.delete("1.0", f"{n - 15000}.0")
        self.log_text.see("end")

    def _pump(self):
        try:
            for _ in range(400):
                msg = self.q.get_nowait()
                kind = msg[0]
                if kind == "log":
                    self._log_line(msg[1])
                elif kind == "progress":
                    _, d, t, label = msg
                    if str(self.pbar.cget("mode")) != "determinate":
                        self.pbar.stop()
                        self.pbar.configure(mode="determinate")
                    self.pbar.configure(maximum=max(1, t), value=d)
                    self.status.set(label or f"{d}/{t}")
                elif kind == "stage":
                    self.status.set(msg[1])
                elif kind == "done":
                    self.pbar.stop()
                    self.pbar.configure(mode="determinate")
                    if msg[1]:
                        self.pbar.configure(value=self.pbar.cget("maximum"))
                    self.status.set("Finished" if msg[1] else "Stopped / failed - see log")
                    for b in self.run_buttons:
                        b.configure(state="normal")
                    self.btn_stop.configure(state="disabled")
                    self.refresh_scan()
        except queue.Empty:
            pass
        self.after(100, self._pump)


def main():
    if "--selftest" in sys.argv:
        return selftest()
    App().mainloop()


def selftest():
    """Non-GUI sanity check of the extraction logic (python vina_gui.py --selftest)."""
    sh = APP_DIR / "vina_pipeline.sh"
    body, warn = extract_embedded_python(sh.read_text(encoding="utf-8"))
    compile(body, "embedded", "exec")
    print(f"embedded analysis code: {len(body.splitlines())} lines, compiles OK, shell-var warning={warn}")
    print(platform.platform())


if __name__ == "__main__":
    main()
