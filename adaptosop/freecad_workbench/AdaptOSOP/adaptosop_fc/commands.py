# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Commands of the AdaptOSOP workbench."""
import os

import FreeCAD as App
import FreeCADGui as Gui

from . import objects, results, runner

TOOLBAR = ["AdaptOSOP_NewStudy", "AdaptOSOP_AddSupport", "AdaptOSOP_AddLoad", "AdaptOSOP_Check", "AdaptOSOP_Run", "AdaptOSOP_ImportDesign"]
RESULTS = ["AdaptOSOP_ShowStress", "AdaptOSOP_ShowDeformed", "AdaptOSOP_ShowSection", "AdaptOSOP_ShowThreshold",
           "AdaptOSOP_PlotLine", "AdaptOSOP_AdvancedView"]
MENU = TOOLBAR + ["Separator"] + RESULTS + ["Separator", "AdaptOSOP_Settings"]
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
    icon = "adaptosop"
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
            _message("AdaptOSOP", "Select a solid part first.", True)
            return
        App.ActiveDocument.openTransaction("AdaptOSOP study")
        st = objects.make_study(sel[0])
        App.ActiveDocument.commitTransaction()
        App.ActiveDocument.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(st)
        _say(f"AdaptOSOP: study '{st.Label}' for '{sel[0].Label}'. Set the material and the problem in the "
             "property view, then select faces and add supports and loads.")


class _AddFaces(_Command):
    maker = None

    def Activated(self):
        refs = _selected_faces()
        if not refs:
            _message("AdaptOSOP", "Select one or more faces of the part first.", True)
            return
        st = _active_study(refs[0][0])
        if st is None:
            st = objects.make_study(refs[0][0])
            _say(f"AdaptOSOP: created study '{st.Label}' for '{refs[0][0].Label}'.")
        App.ActiveDocument.openTransaction("AdaptOSOP " + self.menu)
        obj = type(self).maker(st, refs)
        App.ActiveDocument.commitTransaction()
        App.ActiveDocument.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(obj)
        n = sum(len(f) for _, f in refs)
        _say(f"AdaptOSOP: '{obj.Label}' on {n} face(s); edit it in the property view.")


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
    tip = "Check that the study is complete and write its AdaptOSOP project file"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("AdaptOSOP", "Select a study (or create one first).", True)
            return
        errors = runner.check(st)
        if errors:
            _message("AdaptOSOP: the study is not complete", "\n".join("- " + e for e in errors), True)
            return
        folder, project, _ = runner.prepare(st)
        cmd = runner.adaptosop_command()
        _message("AdaptOSOP", f"The study is complete.\n\nProject file: {project}\n"
                 + (f"AdaptOSOP command: {' '.join(cmd)}" if cmd else
                    "AdaptOSOP was not found: set its command in AdaptOSOP > Settings."))


class Run(_Command):
    icon, menu = "run", "Run"
    tip = "Run the optimization with AdaptOSOP (in the background; progress in the report view)"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("AdaptOSOP", "Select a study (or create one first).", True)
            return
        if st.Name in _running:
            _message("AdaptOSOP", f"'{st.Label}' is already running.")
            return
        try:
            folder, project, result = runner.prepare(st)
            cmd = runner.command_line(project, result)
        except (ValueError, RuntimeError) as e:
            _message("AdaptOSOP: cannot run", str(e), True)
            return
        job = _Job(st, folder, result)
        _running[st.Name] = job
        st.Status = "running"
        _say("AdaptOSOP: " + " ".join(cmd))
        job.start(cmd)


class _Job:
    """A background run: a QProcess polled by a timer (output to the report view and adaptosop.log;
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
        self.log = open(os.path.join(folder, "adaptosop.log"), "w")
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
                _say("AdaptOSOP: " + line)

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
            _message("AdaptOSOP: the run failed", (error or "") + f"\nSee {os.path.join(self.folder, 'adaptosop.log')}", True)
            return
        st.Document.recompute()
        _message("AdaptOSOP: finished", "\n".join(lines))

    def stop(self):
        self.proc.kill()


class ImportDesign(_Command):
    icon, menu = "design", "Import design"
    tip = "Import the optimized design (design.step) of the last run of the study"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("AdaptOSOP", "Select a study.", True)
            return
        step = os.path.join(runner.run_directory(st), "result", "design.step")
        if not os.path.exists(step):
            _message("AdaptOSOP", f"No design yet ({step}): run the study first.", True)
            return
        runner.import_design(st, step)


class _ResultView(_Command):
    """Show one ready-made view of the results pipeline of the study."""
    view = "stress"

    def IsActive(self):
        st = _active_study()
        return st is not None and getattr(st, "Results", None) is not None

    def Activated(self):
        st = _active_study()
        try:
            results.show(st, self.view)
        except RuntimeError as e:
            _message("AdaptOSOP", str(e), True)


class ShowStress(_ResultView):
    icon, menu, view = "stress", "Stress", "stress"
    tip = "Show the optimized design coloured by von Mises stress"


class ShowDeformed(_ResultView):
    icon, menu, view = "deformed", "Deformed shape", "deformed"
    tip = "Show the design on its displaced nodes (magnified; set the factor in the filter)"


class ShowSection(_ResultView):
    icon, menu, view = "section", "Section", "section"
    tip = "Cut the design with a plane (move the plane in the task panel)"


class ShowThreshold(_ResultView):
    icon, menu, view = "threshold", "Density threshold", "threshold"
    tip = "Change the density threshold of the shown design (0.5 by default)"


class PlotLine(_ResultView):
    icon, menu, view = "line", "Plot along line", "line"
    tip = "Plot the stress along a line through the part (set the points, then Plot, in the task panel)"


class AdvancedView(_Command):
    icon, menu = "view", "Advanced view"
    tip = "Open the results in the AdaptOSOP viewer (PyVista: sections, thresholds, screenshots, animation)"

    def Activated(self):
        st = _active_study()
        if st is None:
            _message("AdaptOSOP", "Select a study.", True)
            return
        result = os.path.join(runner.run_directory(st), "result")
        if not os.path.exists(os.path.join(result, "results.vtu")):
            _message("AdaptOSOP", f"No results yet ({result}): run the study first.", True)
            return
        try:
            runner.advanced_view(result)
        except (OSError, RuntimeError) as e:
            _message("AdaptOSOP: cannot open the viewer", str(e), True)


class Settings(_Command):
    icon, menu = "settings", "Settings"
    tip = "Set the command that starts AdaptOSOP"

    def IsActive(self):
        return True

    def Activated(self):
        from PySide import QtGui
        cur = App.ParamGet(runner.PARAMS).GetString("Command", "")
        found = runner.adaptosop_command()
        text, ok = QtGui.QInputDialog.getText(
            Gui.getMainWindow(), "AdaptOSOP settings",
            "Command that starts AdaptOSOP (e.g. /home/me/venv/bin/adaptosop or python3 -m adaptosop);\n"
            "empty: 'adaptosop' on the PATH" + (f" (found: {' '.join(found)})" if found and not cur else ""),
            text=cur)
        if ok:
            runner.set_adaptosop_command(text.strip())


for _name, _cls in (("AdaptOSOP_NewStudy", NewStudy), ("AdaptOSOP_AddSupport", AddSupport), ("AdaptOSOP_AddLoad", AddLoad),
                    ("AdaptOSOP_Check", Check), ("AdaptOSOP_Run", Run), ("AdaptOSOP_ImportDesign", ImportDesign),
                    ("AdaptOSOP_Settings", Settings), ("AdaptOSOP_ShowStress", ShowStress),
                    ("AdaptOSOP_ShowDeformed", ShowDeformed), ("AdaptOSOP_ShowSection", ShowSection),
                    ("AdaptOSOP_ShowThreshold", ShowThreshold), ("AdaptOSOP_PlotLine", PlotLine),
                    ("AdaptOSOP_AdvancedView", AdvancedView)):
    Gui.addCommand(_name, _cls())
