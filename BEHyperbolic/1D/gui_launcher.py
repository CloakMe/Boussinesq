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

Sequences of runs. The fields --h (grid step), --beta1 (dispersion; --bt1 in the twowaves scripts)
and --c (speed), where they are single float options, take several values, separated by spaces or
commas, e.g. 0.4 0.2 0.1. The script then runs once for every combination of the values of the
lists (one list: h, beta1 or c; two: h:c, h:beta1, c:beta1; three: h:c:beta1), h outermost and c
innermost, one run after another (a run with plots waits until its windows are closed; use
--no-plot for an unattended sequence). If the script has --tau, it is halved from one h of the list
to the next, starting from the value in the form (an empty --tau without a default is left to the
script, e.g. h/2 in run_be2d.py); it does not change with beta1 or c. A --save name gets
_h<value>_beta1<value>_c<value> (the lists only) before its extension, so the runs do not overwrite
each other. With three lists, or more than 12 runs, the launcher asks before it starts.
Auto save (check box above the command line, for scripts with --save): every run is saved under a
name made of the base name (suggested: the script name without run_, e.g. be2d; editable) and the
values of the run, e.g. be2d_L30x27_h01_tau005_bt3_c045_O4.npz: domain, h, tau, beta1, c and the
order of approximation, each where the script has the option and its value is known (for an empty
--order, --start-x, --end-x the "default N" of the help text is used; an empty --c of
run_test_be1d.py, whose default depends on --ic, is left out). It replaces the --save field.
Before a sequence starts, every run is checked against the stability condition of the chosen
schemes, for the scripts that have the option --check-stability (run_test_be1d.py, run_be2d.py; the
launcher calls it itself, so it is not in the form). If a run fails, all the verdicts are reported
and no run is started. A run that ends with an error stops the sequence.
"""
import argparse
import itertools
import json
import os
import queue
import re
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


CHECK = "check_stability"           # dest of the option the launcher passes itself


SEQUENCES = {"h": "h", "beta1": "beta1", "bt1": "beta1", "c": "c"}   # dest -> the parameter a list varies
ASK_ABOVE = 12                      # more runs than this: ask before starting


def is_step(a, dest="h"):
    """The single float option --h (or --tau)."""
    return a["dest"] == dest and a["kind"] == "value" and a["type"] == "float" and a["nargs"] is None


def base_name(path):
    """Suggested base of the Auto save names: the script name without run_ / test_ (run_be2d.py -> be2d)."""
    stem = os.path.splitext(os.path.basename(path))[0]
    for prefix in ("run_test_", "run_", "test_"):
        if stem.startswith(prefix):
            return stem[len(prefix):]
    return stem


def sequence_of(a):
    """"h", "beta1" or "c" if the option is a single float that takes a list of values in the form
    (--h, --beta1 or --bt1, --c), else None."""
    return SEQUENCES.get(a["dest"]) if is_step(a, a["dest"]) else None


def main_gui():
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    from tkinter.scrolledtext import ScrolledText

    class App(tk.Tk):
        def __init__(self):
            super().__init__()
            self.title(TITLE)
            self.geometry("1250x820")
            self.proc, self.q, self.cache = None, queue.Queue(), {}
            self.busy, self.cancel = False, threading.Event()
            self.checkable = self.has_tau = self.can_save = False    # of the current script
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
            auto = ttk.Frame(right)
            auto.pack(fill=tk.X, pady=(6, 0))
            self.auto = tk.BooleanVar(value=False)
            self.base = tk.StringVar()
            self.auto_cb = ttk.Checkbutton(auto, text="Auto save   base name:", variable=self.auto,
                                           command=self._show_cmd, state=tk.DISABLED)
            self.auto_cb.pack(side=tk.LEFT)
            ttk.Entry(auto, textvariable=self.base, width=16).pack(side=tk.LEFT, padx=4)
            ttk.Label(auto, text="+ _L<domain>_h_tau_bt_c_O<order>.npz", foreground="#777").pack(side=tk.LEFT)
            self.base.trace_add("write", lambda *_: self._show_cmd())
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
            actions = info["actions"] if info and "actions" in info else []
            self.checkable = any(a["dest"] == CHECK for a in actions)
            self.has_tau = any(is_step(a, "tau") for a in actions)
            self.can_save = any(a["dest"] == "save" and a["kind"] == "value" for a in actions)
            self.auto_cb.config(state=tk.NORMAL if self.can_save else tk.DISABLED)
            self.base.set(base_name(path))
            self.desc.delete("1.0", tk.END)
            if info is None:
                self.desc.insert(tk.END, (_module_doc(path) or lab) + "\n\n(no command-line options)")
            elif "error" in info:
                self.desc.insert(tk.END, "could not read the options:\n" + info["error"])
            else:
                self.desc.insert(tk.END, info["description"].strip() or _module_doc(path))
                for i, a in enumerate(a for a in actions if a["dest"] != CHECK):
                    self._row(i, a)
            self.form.columnconfigure(1, weight=1)
            self.run_btn.config(state=tk.NORMAL if not self.busy else tk.DISABLED)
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
            if sequence_of(a):
                hint = (hint + "  " if hint else "") + "several values: one run for each" + \
                    (", tau halved from one h to the next" if self.has_tau and sequence_of(a) == "h" else "")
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

        def _lists(self):
            """[(parameter, dest, values)] of the fields --h, --beta1, --c that hold several values,
            in this order. ValueError if a value is not a number (h: not a positive one)."""
            found = {}
            for a, get in self.rows:
                name = sequence_of(a)
                vals = get().replace(",", " ").split() if name else []
                if len(vals) > 1:
                    for v in vals:
                        if not (float(v) > 0 or name != "h"):
                            raise ValueError(f"h = {v}")
                    found[name] = (name, a["dest"], vals)
            return [found[k] for k in ("h", "beta1", "c") if k in found]

        def _runs(self):
            """[(arguments, label)] of the runs: one, or one for every combination of the values of
            the lists in --h, --beta1, --c (h outermost, c innermost), with tau halved from one h to
            the next. ValueError if a list or the tau of an h list are not numbers."""
            lists = self._lists()
            auto = self.can_save and self.auto.get()
            if not lists:
                return [(self._args({"save": self._auto_name({})} if auto else None), "")]
            values = {a["dest"]: get() for a, get in self.rows if a["kind"] == "value"}
            defaults = {a["dest"]: a["default"] for a, _ in self.rows}
            tau = (values.get("tau") or defaults.get("tau")) if self.has_tau and lists[0][0] == "h" else None
            if tau:
                float(tau)
            save = values.get("save")
            runs = []
            for combo in itertools.product(*(range(len(vals)) for _, _, vals in lists)):
                over, label = {}, []
                for (name, dest, vals), i in zip(lists, combo):
                    over[dest] = vals[i]
                    label.append(f"{name} = {vals[i]}")
                    if name == "h" and tau:
                        over["tau"] = f"{float(tau) / 2**i:.12g}"
                        label.append(f"tau = {over['tau']}")
                if auto:
                    over["save"] = self._auto_name(over)
                elif save:
                    root, ext = os.path.splitext(save)
                    over["save"] = root + "".join(f"_{name}{vals[i]}" for (name, _, vals), i in zip(lists, combo)) + ext
                runs.append((self._args(over), ", ".join(label)))
            return runs

        def _auto_name(self, over):
            """The --save name of Auto save for one run: the base name and the values of the run
            (those of `over`, else of the form, else the defaults), each only if the script has the
            option and its value is known:
                <base>_L<domain>_h<h>_tau<tau>_bt<beta1>_c<c>_O<order>.npz
            Numbers are written without the decimal point (0.45 -> 045, 3 -> 3, -60 -> m60). Domain:
            L<L>, L<x_end>x<y_end> (x<...> after an L), L<end_x> or L<start_x>x<end_x>."""
            val, helps = {}, {}
            for a, get in self.rows:
                if a["kind"] == "value":
                    v = over.get(a["dest"], get())
                    val[a["dest"]] = v if v != "" else (a["default"] or "")
                    helps[a["dest"]] = a["help"]
            for d in ("order", "start_x", "end_x"):     # empty, the default only in the help: "default 2"
                m = re.search(r"default (-?[\d.]+\d|-?\d)", helps.get(d, ""))
                if d in val and not val[d] and m:
                    val[d] = m.group(1)
            g = lambda *dests: next((val[d] for d in dests if val.get(d)), "")

            def tok(v):
                try:
                    return f"{float(v):g}".replace("-", "m").replace(".", "")
                except ValueError:
                    return "".join(ch for ch in v if ch.isalnum())

            parts = [self.base.get().strip() or base_name(self.path)]
            if g("L"):
                parts.append("L" + tok(g("L")))
            ends = [tok(val[d]) for d in ("x_end", "y_end") if val.get(d)]
            if ends:
                parts.append(("x" if g("L") else "L") + "x".join(ends))
            if g("end_x"):
                sym = not g("start_x") or tok(g("start_x")) == "m" + tok(g("end_x"))
                parts.append("L" + ("" if sym else tok(g("start_x")) + "x") + tok(g("end_x")))
            tau = g("tau")
            if not tau and "h/2" in helps.get("tau", "") and g("h"):      # run_be2d.py: default h/2
                try:
                    tau = f"{float(g('h')) / 2:.12g}"
                except ValueError:
                    pass
            for key, v in (("h", g("h")), ("tau", tau), ("bt", g("beta1", "bt1")), ("c", g("c")),
                           ("O", g("order", "accuracy", "h_order"))):
                if v:
                    parts.append(key + tok(v))
            return "_".join(parts) + ".npz"

        def _args(self, over=None):
            args = []
            for a, get in self.rows:
                val = (over or {}).get(a["dest"], get()) if a["kind"] == "value" else get()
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

        @staticmethod
        def _line(path, args):
            q = lambda s: f'"{s}"' if (" " in s or not s) else s
            return ("py -3.14 " + " ".join(c for c in command(path) if c != "-u") + " " +
                    " ".join(q(s) for s in args)).strip()

        def _show_cmd(self):
            if not self.path:
                return
            try:
                runs = self._runs()
            except ValueError:
                runs = [(self._args(), "")]
            line = self._line(self.path, runs[0][0]) + (f"     (run 1 of {len(runs)})" if len(runs) > 1 else "")
            self.cmd.delete(0, tk.END)
            self.cmd.insert(0, line)

        # --- running ----------------------------------------------------------------------------
        def _run(self):
            if self.busy or not self.path:
                return
            try:
                lists, runs = self._lists(), self._runs()
            except ValueError as e:
                self.out.insert(tk.END, f"\n[not started: the values of a list (h, beta1, c) and the tau of an "
                                        f"h list must be numbers, h positive ({e})]\n")
                self.out.see(tk.END)
                return
            if len(lists) == 3 or len(runs) > ASK_ABOVE:
                sizes = " x ".join(f"{len(vals)} {name}" for name, _, vals in lists)
                if not messagebox.askyesno(TITLE, f"{len(runs)} runs ({sizes}), one after another.\n\nContinue?"):
                    self.out.insert(tk.END, f"\n[not started: {len(runs)} runs ({sizes}) declined]\n")
                    self.out.see(tk.END)
                    return
            self.busy = True
            self.cancel.clear()
            threading.Thread(target=self._worker, args=(self.path, runs, len(runs) > 1 and self.checkable),
                             daemon=True).start()
            self.run_btn.config(state=tk.DISABLED)
            self.stop_btn.config(state=tk.NORMAL)
            self.status.config(text=f"running {os.path.basename(self.path)} ...")

        def _spawn(self, path, args):
            env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUNBUFFERED="1")
            self.proc = subprocess.Popen([sys.executable] + command(path) + args, cwd=os.path.dirname(path),
                                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                         encoding="utf-8", errors="replace", env=env,
                                         creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            return self.proc

        def _worker(self, path, runs, check):
            """Background thread: the stability check of all the runs, then the runs one after another."""
            put, n, rc = self.q.put, len(runs), 0
            where = os.path.relpath(os.path.dirname(path), HERE)
            if check:
                put(f"\n[checking the stability condition of the {n} runs]\n")
                bad = 0
                for i, (args, label) in enumerate(runs):
                    if self.cancel.is_set():
                        break
                    p = self._spawn(path, args + ["--check-stability"])
                    put(f"run {i + 1}: {label}\n" + p.communicate()[0])
                    bad += p.returncode != 0
                if bad and not self.cancel.is_set():
                    put(f"[not started: {bad} of the {n} runs do not meet the stability condition]\n")
                    self.proc = None
                    put(("done", 3))
                    return
            for i, (args, _) in enumerate(runs):
                if self.cancel.is_set():
                    break
                put(f"\n[{where}] " + (f"run {i + 1} of {n} " if n > 1 else "") + f"$ {self._line(path, args)}\n")
                p = self._spawn(path, args)
                for line in p.stdout:
                    put(line)
                rc = p.wait()
                if rc and i + 1 < n and not self.cancel.is_set():
                    put(f"[exit code {rc}: the remaining {n - i - 1} runs are not started]\n")
                    break
            self.proc = None
            put(("done", rc))

        def _poll(self):
            try:
                while True:
                    item = self.q.get_nowait()
                    if isinstance(item, tuple):
                        self.out.insert(tk.END, f"[finished, exit code {item[1]}]\n")
                        self.status.config(text="done" if item[1] == 0 else f"exit code {item[1]}")
                        self.busy = False
                        self.run_btn.config(state=tk.NORMAL)
                        self.stop_btn.config(state=tk.DISABLED)
                    else:
                        self.out.insert(tk.END, item)
                    self.out.see(tk.END)
            except queue.Empty:
                pass
            self.after(100, self._poll)

        def _stop(self):
            if self.busy:
                self.cancel.set()                      # no further run of a sequence
                p = self.proc
                if p and p.poll() is None:
                    p.kill()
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
