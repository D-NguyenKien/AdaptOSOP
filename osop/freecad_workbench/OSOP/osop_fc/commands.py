# Copyright (c) 2026 D. Nguyen Kien. Part of OSOP, released under the MIT License (see LICENSE).
"""Commands of the OSOP workbench."""
import os

import FreeCAD as App
import FreeCADGui as Gui

from . import objects, runner

TOOLBAR = ["OSOP_NewStudy", "OSOP_AddSupport", "OSOP_AddLoad", "OSOP_Check", "OSOP_Run", "OSOP_ImportDesign"]
MENU = TOOLBAR + ["Separator", "OSOP_Settings"]
_running = {}           # study name -> QProcess (kept alive while it runs)


def _say(text):
    App.Console.PrintMessage(text.rstrip("\n") + "\n")


def _message(title, text, error=False):
    from PySide import QtGui
    box = QtGui.QMessageBox.critical if error else QtGui.QMessageBox.information
    box(Gui.getMainWindow(), title, text)


def _active_study(part=None):
    """The study of ``part``, the selected study, or the only study of the document."""
    doc = App.ActiveDocument
    if doc is None:
        return None
    all_ = objects.studies(doc)
    if part is not None:
        mine = [s for s in all_ if s.Part == part]
        if mine:
            return mine[0]
    for o in Gui.Selection.getSelection():
        if objects.kind(o) == objects.Study.TYPE:
            return o
        st = objects.study_of(o)
        if st is not None:
            return st
    return all_[0] if len(all_) == 1 else None


def _selected_faces():
    """[(object, (face names...))] of the faces selected in the 3D view."""
    refs = []
    for sel in Gui.Selection.getSelectionEx():
        faces = tuple(n for n in sel.SubElementNames if n.startswith("Face"))
        if faces:
            refs.append((sel.Object, faces))
    return refs


class _Command:
    icon = "osop"
    menu = ""
    tip = ""

    def GetResources(self):
        return {"Pixmap": objects.icon(self.icon), "MenuText": self.menu, "ToolTip": self.tip}

    def IsActive(self):
        return App.ActiveDocument is not None


class NewStudy(_Command):
    icon, menu = "study", "New study"
    tip = "Select a solid, then create a topology optimization study for it"

    def Activated(self):
        sel = [o for o in Gui.Selection.getSelection() if getattr(o, "Shape", None) and o.Shape.Solids]
        if not sel:
            _message("OSOP", "Select a solid part first.", True)
            return
        App.ActiveDocument.openTransaction("OSOP study")
        st = objects.make_study(sel[0])
        App.ActiveDocument.commitTransaction()
        App.ActiveDocument.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(st)
        _say(f"OSOP: study '{st.Label}' for '{sel[0].Label}'. Set the material and the problem in the "
             "property view, then select faces and add supports and loads.")


class _AddFaces(_Command):
    maker = None

    def Activated(self):
        refs = _selected_faces()
        if not refs:
            _message("OSOP", "Select one or more faces of the part first.", True)
            return
        st = _active_study(refs[0][0])
        if st is None:
            st = objects.make_study(refs[0][0])
            _say(f"OSOP: created study '{st.Label}' for '{refs[0][0].Label}'.")
        App.ActiveDocument.openTransaction("OSOP " + self.menu)
        obj = type(self).maker(st, refs)
        App.ActiveDocument.commitTransaction()
        App.ActiveDocument.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(obj)
        n = sum(len(f) for _, f in refs)
        _say(f"OSOP: '{obj.Label}' on {n} face(s); edit it in the property view.")


class AddSupport(_AddFaces):
    icon, menu = "support", "Support"
    tip = "Hold the selected faces (all directions by default; see FixX/FixY/FixZ)"
    maker = staticmethod(objects.make_support)


class AddLoad(_AddFaces):
    icon, menu = "load", "Load"
    tip = "Load the selected faces with a total force (N) or a pressure (MPa)"
    maker = staticmethod(objects.make_load)


class Check(_Command):
    icon, menu = "check", "Check study"
    tip = "Check that the study is complete and write its OSOP project file"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("OSOP", "Select a study (or create one first).", True)
            return
        errors = runner.check(st)
        if errors:
            _message("OSOP: the study is not complete", "\n".join("- " + e for e in errors), True)
            return
        folder, project, _ = runner.prepare(st)
        cmd = runner.osop_command()
        _message("OSOP", f"The study is complete.\n\nProject file: {project}\n"
                 + (f"OSOP command: {' '.join(cmd)}" if cmd else
                    "OSOP was not found: set its command in OSOP > Settings."))


class Run(_Command):
    icon, menu = "run", "Run"
    tip = "Run the optimization with OSOP (in the background; progress in the report view)"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("OSOP", "Select a study (or create one first).", True)
            return
        if st.Name in _running:
            _message("OSOP", f"'{st.Label}' is already running.")
            return
        try:
            folder, project, result = runner.prepare(st)
            cmd = runner.command_line(project, result)
        except (ValueError, RuntimeError) as e:
            _message("OSOP: cannot run", str(e), True)
            return
        job = _Job(st, folder, result)
        _running[st.Name] = job
        st.Status = "running"
        _say("OSOP: " + " ".join(cmd))
        job.start(cmd)


class _Job:
    """A background run: a QProcess polled by a timer (output to the report view and osop.log;
    the study is updated when the process ends)."""

    def __init__(self, study, folder, result):
        from PySide import QtCore
        self.study, self.folder, self.result = study, folder, result
        self.proc = QtCore.QProcess()
        self.proc.setWorkingDirectory(folder)
        env = QtCore.QProcessEnvironment()
        for k, v in runner.clean_env().items():
            env.insert(k, v)
        self.proc.setProcessEnvironment(env)
        self.proc.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        self.log = open(os.path.join(folder, "osop.log"), "w")
        self.timer = QtCore.QTimer()
        self.timer.setInterval(300)
        self.timer.timeout.connect(self.poll)

    def start(self, cmd):
        self.proc.start(cmd[0], cmd[1:])
        if not self.proc.waitForStarted(10000):
            self.end(f"could not start {cmd[0]}")
            return
        self.timer.start()

    def output(self):
        text = bytes(self.proc.readAllStandardOutput()).decode(errors="replace")
        if text:
            self.log.write(text)
            self.log.flush()
            for line in text.splitlines():
                _say("OSOP: " + line)

    def poll(self):
        from PySide import QtCore
        self.output()
        if self.proc.state() == QtCore.QProcess.NotRunning:
            self.end()

    def end(self, error=None):
        self.timer.stop()
        self.output()
        self.log.close()
        _running.pop(self.study.Name, None)
        st = self.study
        lines = [] if error else runner.finish(st, self.result)
        if not lines:
            st.Status = "failed" + (f" ({error})" if error else f" (exit code {self.proc.exitCode()})")
            _message("OSOP: the run failed", (error or "") + f"\nSee {os.path.join(self.folder, 'osop.log')}", True)
            return
        st.Document.recompute()
        _message("OSOP: finished", "\n".join(lines))

    def stop(self):
        self.proc.kill()


class ImportDesign(_Command):
    icon, menu = "design", "Import design"
    tip = "Import the optimized design (design.step) of the last run of the study"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("OSOP", "Select a study.", True)
            return
        step = os.path.join(runner.run_directory(st), "result", "design.step")
        if not os.path.exists(step):
            _message("OSOP", f"No design yet ({step}): run the study first.", True)
            return
        runner.import_design(st, step)


class Settings(_Command):
    icon, menu = "settings", "Settings"
    tip = "Set the command that starts OSOP"

    def IsActive(self):
        return True

    def Activated(self):
        from PySide import QtGui
        cur = App.ParamGet(runner.PARAMS).GetString("Command", "")
        found = runner.osop_command()
        text, ok = QtGui.QInputDialog.getText(
            Gui.getMainWindow(), "OSOP settings",
            "Command that starts OSOP (e.g. /home/me/venv/bin/osop or python3 -m osop);\n"
            "empty: 'osop' on the PATH" + (f" (found: {' '.join(found)})" if found and not cur else ""),
            text=cur)
        if ok:
            runner.set_osop_command(text.strip())


for _name, _cls in (("OSOP_NewStudy", NewStudy), ("OSOP_AddSupport", AddSupport), ("OSOP_AddLoad", AddLoad),
                    ("OSOP_Check", Check), ("OSOP_Run", Run), ("OSOP_ImportDesign", ImportDesign),
                    ("OSOP_Settings", Settings)):
    Gui.addCommand(_name, _cls())
