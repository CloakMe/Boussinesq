"""GUI launcher for the onewave and twowaves Python starters.

    py -3.14 gui_launcher.py

Left: the runnable scripts of onewave/python and twowaves/python. For a script with command-line
options, the form is built from the script's own argparse definition: it is read by running the
script in a separate process with ArgumentParser.parse_args intercepted, so the form always
matches the script. Flags become check boxes, choices become drop-down lists (several check boxes
for nargs='+'), file options get a Browse button. Only values that differ from the defaults are
passed. Scripts without options (the self-tests) just run; pytest files
without a __main__ block (onewave/python/test_schemes.py) run through pytest.

The script runs as a separate process in its own folder (Stop kills it). Its output streams into
the window; its plot windows open as usual. The equivalent command line is shown above the output.
"""
import argparse
import json
import os
import queue
import runpy
import subprocess
import sys
import threading

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDERS = ("onewave/python", "twowaves/python")
TITLE = "Boussinesq 1D starters"


# --- reading a script's options (runs in a child process: --describe PATH) ------------------------
class _Captured(Exception):
    pass


def describe(path):
    """Print the argparse actions of the script at `path` as JSON (null if it has no parser)."""
    path = os.path.abspath(path)
    folder = os.path.dirname(path)
    os.chdir(folder)
    sys.path.insert(0, folder)
    sys.argv = [path]
    found = {}

    def capture(self, args=None, namespace=None):
        found["parser"] = self
        raise _Captured

    argparse.ArgumentParser.parse_args = capture
    argparse.ArgumentParser.parse_known_args = lambda self, *a, **k: capture(self)
    try:
        runpy.run_path(path, run_name="__main__")
    except _Captured:
        pass
    except SystemExit:
        pass
    p = found.get("parser")
    if p is None:
        print(json.dumps(None))
        return
    acts = []
    for a in p._actions:
        if isinstance(a, argparse._HelpAction):
            continue
        kind = ("flag_true" if isinstance(a, argparse._StoreTrueAction) else
                "flag_false" if isinstance(a, argparse._StoreFalseAction) else "value")
        tname = getattr(a.type, "__name__", "str") if a.type else "str"
        acts.append({
            "dest": a.dest, "opts": list(a.option_strings), "kind": kind, "nargs": a.nargs,
            "choices": [str(c) for c in a.choices] if a.choices else None,
            "default": None if a.default is None or a.default is argparse.SUPPRESS else
            (" ".join(map(str, a.default)) if isinstance(a.default, (list, tuple)) else str(a.default)),
            "help": (a.help or "").replace("%%", "%"), "metavar": a.metavar if isinstance(a.metavar, str) else None,
            "type": tname, "required": bool(a.required),
        })
    print(json.dumps({"description": p.description or "", "actions": acts}))


# --- the GUI --------------------------------------------------------------------------------------
def scripts():
    """(label, path) of the runnable scripts: a __main__ block or a pytest file test_*.py; not a GUI."""
    out = []
    for folder in FOLDERS:
        d = os.path.join(HERE, folder)
        if not os.path.isdir(d):
            continue
        for f in sorted(os.listdir(d)):
            if not f.endswith(".py") or f.startswith("gui_"):
                continue
            path = os.path.join(d, f)
            try:
                src = open(path, encoding="utf-8").read()
            except OSError:
                continue
            if "__main__" in src or f.startswith("test_"):
                out.append((f"{folder.split('/')[0]}/{f}", path))
    return out


def command(path):
    """Interpreter arguments that run `path`: directly, or through pytest for a test file without __main__."""
    src = open(path, encoding="utf-8").read()
    if "__main__" not in src and os.path.basename(path).startswith("test_"):
        return ["-m", "pytest", "-q", os.path.basename(path)]
    return ["-u", os.path.basename(path)]


def is_file_option(a):
    text = " ".join(filter(None, [a["dest"], a.get("metavar") or "", a["help"]])).lower()
    return any(w in text for w in ("file", ".npz", "save"))


def main_gui():
    import tkinter as tk
    from tkinter import filedialog, ttk
    from tkinter.scrolledtext import ScrolledText

    class App(tk.Tk):
        def __init__(self):
            super().__init__()
            self.title(TITLE)
            self.geometry("1250x820")
            self.proc, self.q, self.cache = None, queue.Queue(), {}
            self.items = scripts()
            self.rows = []           # (action, getter) of the current form
            self.path = None
            self._build()
            self.after(100, self._poll)

        def _build(self):
            pw = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
            pw.pack(fill=tk.BOTH, expand=True)
            left = ttk.Frame(pw, padding=6)
            mid = ttk.Frame(pw, padding=6)
            right = ttk.Frame(pw, padding=6)
            pw.add(left, weight=0)
            pw.add(mid, weight=1)
            pw.add(right, weight=2)

            ttk.Label(left, text="Scripts").pack(anchor=tk.W)
            self.lb = tk.Listbox(left, width=30, exportselection=False)
            for lab, _ in self.items:
                self.lb.insert(tk.END, lab)
            self.lb.pack(fill=tk.Y, expand=True)
            self.lb.bind("<<ListboxSelect>>", lambda e: self._select())

            self.desc = tk.Text(mid, height=9, wrap=tk.WORD, font=("Consolas", 9), background="#f4f4f4")
            self.desc.pack(fill=tk.X)
            canvas = tk.Canvas(mid, highlightthickness=0)
            sb = ttk.Scrollbar(mid, orient=tk.VERTICAL, command=canvas.yview)
            self.form = ttk.Frame(canvas)
            self.form.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all")))
            canvas.create_window((0, 0), window=self.form, anchor=tk.NW)
            canvas.configure(yscrollcommand=sb.set)
            canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, pady=4)
            sb.pack(side=tk.LEFT, fill=tk.Y, pady=4)
            canvas.bind_all("<MouseWheel>", lambda e: canvas.yview_scroll(int(-e.delta / 120), "units")
                            if str(e.widget).startswith(str(canvas)) else None)

            bar = ttk.Frame(right)
            bar.pack(fill=tk.X)
            self.run_btn = ttk.Button(bar, text="Run", command=self._run, state=tk.DISABLED)
            self.run_btn.pack(side=tk.LEFT)
            self.stop_btn = ttk.Button(bar, text="Stop", command=self._stop, state=tk.DISABLED)
            self.stop_btn.pack(side=tk.LEFT, padx=4)
            ttk.Button(bar, text="Defaults", command=self._select).pack(side=tk.LEFT)
            ttk.Button(bar, text="Clear output", command=lambda: self.out.delete("1.0", tk.END)).pack(side=tk.LEFT, padx=4)
            self.status = ttk.Label(bar, text="select a script", foreground="#555")
            self.status.pack(side=tk.LEFT, padx=8)
            ttk.Label(right, text="Command line (run in the script's folder)").pack(anchor=tk.W, pady=(6, 0))
            self.cmd = ttk.Entry(right)
            self.cmd.pack(fill=tk.X)
            ttk.Label(right, text="Output").pack(anchor=tk.W, pady=(6, 0))
            self.out = ScrolledText(right, font=("Consolas", 9), wrap=tk.WORD)   # long lines wrap at the right edge
            self.out.pack(fill=tk.BOTH, expand=True)

        # --- form -----------------------------------------------------------------------------
        def _describe(self, path):
            if path not in self.cache and "argparse" not in open(path, encoding="utf-8").read():
                self.cache[path] = None                 # no options (and do not run it to find out)
            if path not in self.cache:
                r = subprocess.run([sys.executable, os.path.abspath(__file__), "--describe", path],
                                   capture_output=True, text=True, encoding="utf-8",
                                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                try:
                    self.cache[path] = json.loads(r.stdout.strip().splitlines()[-1])
                except (ValueError, IndexError):
                    self.cache[path] = {"error": r.stderr[-2000:]}
            return self.cache[path]

        def _select(self):
            sel = self.lb.curselection()
            if not sel:
                return
            lab, path = self.items[sel[0]]
            self.path = path
            self.status.config(text="reading options ...")
            self.update_idletasks()
            info = self._describe(path)
            for w in self.form.winfo_children():
                w.destroy()
            self.rows = []
            self.desc.delete("1.0", tk.END)
            if info is None:
                self.desc.insert(tk.END, (_module_doc(path) or lab) + "\n\n(no command-line options)")
            elif "error" in info:
                self.desc.insert(tk.END, "could not read the options:\n" + info["error"])
            else:
                self.desc.insert(tk.END, info["description"].strip() or _module_doc(path))
                for i, a in enumerate(info["actions"]):
                    self._row(i, a)
            self.form.columnconfigure(1, weight=1)
            self.run_btn.config(state=tk.NORMAL if not self.proc else tk.DISABLED)
            self.status.config(text=lab)
            self._show_cmd()

        def _row(self, i, a):
            name = a["opts"][0] if a["opts"] else a["dest"]
            ttk.Label(self.form, text=name).grid(row=2 * i, column=0, sticky=tk.W, padx=(0, 6))
            cell = ttk.Frame(self.form)
            cell.grid(row=2 * i, column=1, sticky=tk.EW)
            default = a["default"]
            if a["kind"] in ("flag_true", "flag_false"):
                var = tk.BooleanVar(value=False)
                ttk.Checkbutton(cell, variable=var, command=self._show_cmd).pack(anchor=tk.W)
                get = lambda var=var: var.get()
            elif a["choices"] and a["nargs"] in ("+", "*"):
                chosen = set((default or "").split())
                vs = []
                for c in a["choices"]:
                    v = tk.BooleanVar(value=c in chosen)
                    ttk.Checkbutton(cell, text=c, variable=v, command=self._show_cmd).pack(side=tk.LEFT)
                    vs.append((c, v))
                get = lambda vs=vs: " ".join(c for c, v in vs if v.get())
            elif a["choices"]:
                # an optional option without a default: an empty entry first, so that it is not passed
                # unless chosen (a positional or required one starts at its first choice)
                optional = default is None and a["opts"] and not a["required"]
                values = [""] + a["choices"] if optional else a["choices"]
                var = tk.StringVar(value=default if default is not None else values[0])
                cb = ttk.Combobox(cell, textvariable=var, values=values, state="readonly", width=18)
                cb.pack(anchor=tk.W)
                var.trace_add("write", lambda *_: self._show_cmd())
                get = lambda var=var: var.get()
            else:
                var = tk.StringVar(value=default if default is not None else "")
                ttk.Entry(cell, textvariable=var).pack(side=tk.LEFT, fill=tk.X, expand=True)
                if is_file_option(a):
                    save = "save" in a["dest"]
                    ttk.Button(cell, text="...", width=3,
                               command=lambda var=var, save=save: self._browse(var, save)).pack(side=tk.LEFT)
                var.trace_add("write", lambda *_: self._show_cmd())
                get = lambda var=var: var.get().strip()
            hint = a["help"]
            if default not in (None, "", "False") and a["kind"] == "value":
                hint = (hint + "  " if hint else "") + f"[default {default}]"
            if hint:
                ttk.Label(self.form, text=hint, foreground="#777", wraplength=420, justify=tk.LEFT).grid(
                    row=2 * i + 1, column=1, sticky=tk.W, pady=(0, 4))
            self.rows.append((a, get))

        def _browse(self, var, save):
            folder = os.path.dirname(self.path)
            ask = filedialog.asksaveasfilename if save else filedialog.askopenfilename
            f = ask(initialdir=folder, filetypes=[("numpy", "*.npz"), ("MATLAB", "*.mat"), ("all", "*.*")])
            if f:
                f = os.path.normpath(f)
                var.set(os.path.relpath(f, folder) if f.lower().startswith(folder.lower()) else f)

        def _args(self):
            args = []
            for a, get in self.rows:
                val = get()
                if a["kind"] == "flag_true":
                    if val:
                        args.append(a["opts"][0])
                    continue
                if a["kind"] == "flag_false":
                    if val:
                        args.append(a["opts"][0])
                    continue
                if not a["opts"]:                      # positional
                    if val:
                        args += val.split() if a["nargs"] in ("+", "*") else [val]
                    continue
                default = a["default"] if a["default"] is not None else ""
                if val == "" or val == default:
                    continue
                if a["nargs"] in ("+", "*"):
                    args += [a["opts"][0]] + val.split()
                else:
                    args += [a["opts"][0], val]
            return args

        def _show_cmd(self):
            if not self.path:
                return
            q = lambda s: f'"{s}"' if (" " in s or not s) else s
            line = "py -3.14 " + " ".join(c for c in command(self.path) if c != "-u") + " " + \
                " ".join(q(s) for s in self._args())
            self.cmd.delete(0, tk.END)
            self.cmd.insert(0, line.strip())

        # --- running ----------------------------------------------------------------------------
        def _run(self):
            if self.proc or not self.path:
                return
            args = self._args()
            folder = os.path.dirname(self.path)
            self.out.insert(tk.END, f"\n[{os.path.relpath(folder, HERE)}] $ {self.cmd.get()}\n")
            self.out.see(tk.END)
            env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUNBUFFERED="1")
            self.proc = subprocess.Popen([sys.executable] + command(self.path) + args, cwd=folder,
                                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                         encoding="utf-8", errors="replace", env=env,
                                         creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            threading.Thread(target=self._reader, args=(self.proc,), daemon=True).start()
            self.run_btn.config(state=tk.DISABLED)
            self.stop_btn.config(state=tk.NORMAL)
            self.status.config(text=f"running {os.path.basename(self.path)} ...")

        def _reader(self, proc):
            for line in proc.stdout:
                self.q.put(line)
            proc.wait()
            self.q.put(("done", proc.returncode))

        def _poll(self):
            try:
                while True:
                    item = self.q.get_nowait()
                    if isinstance(item, tuple):
                        self.out.insert(tk.END, f"[finished, exit code {item[1]}]\n")
                        self.status.config(text="done" if item[1] == 0 else f"exit code {item[1]}")
                        self.proc = None
                        self.run_btn.config(state=tk.NORMAL)
                        self.stop_btn.config(state=tk.DISABLED)
                    else:
                        self.out.insert(tk.END, item)
                    self.out.see(tk.END)
            except queue.Empty:
                pass
            self.after(100, self._poll)

        def _stop(self):
            if self.proc:
                self.proc.kill()
                self.out.insert(tk.END, "[stopped]\n")

    App().mainloop()


def _module_doc(path):
    import ast
    try:
        return ast.get_docstring(ast.parse(open(path, encoding="utf-8").read())) or ""
    except (OSError, SyntaxError):
        return ""


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--describe":
        describe(sys.argv[2])
    else:
        main_gui()
