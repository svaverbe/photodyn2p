#!/usr/bin/env python3
"""
fix_console_shutdown.py - fix the hang of exoplanetpie on exit (independent of photodyn).

    python fix_console_shutdown.py /path/to/exoplanetpie

Console.py redirects stdout/stderr to two queues that are read by two QThreads in an endless loop
(while True: queue.get()). The loops never stop, so on exit Qt reports "QThread: Destroyed while thread ''
is still running" and the program hangs or aborts. The fix: the loop stops on a None sentinel, and a new
method Console.shutdown() (connected to QApplication.aboutToQuit) restores the standard streams, sends the
sentinel and waits for both threads. Backup: Console.py.before_fix. Safe to run again.
"""
import os
import shutil
import sys


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    path = os.path.join(os.path.abspath(sys.argv[1]), "Console.py")
    raw = open(path, "rb").read()
    try:
        s, enc = raw.decode("utf-8"), "utf-8"
    except UnicodeDecodeError:
        s, enc = raw.decode("latin-1"), "latin-1"
    if "def shutdown" in s:
        print("Console.py already contains the fix: nothing to change")
        return
    nl = "\r\n" if "\r\n" in s else "\n"
    t = s.replace("\r\n", "\n")
    steps = [
        ("from PySide6.QtWidgets import  QWidget\n", "from PySide6.QtWidgets import  QWidget, QApplication\n"),
        ("            text = self.queue.get()\n",
         "            text = self.queue.get()\n"
         "            if text is None:                 # stop signal from Console.shutdown()\n"
         "                break\n"),
        ("        self.start()\n\n    def stop (self):",
         "        self.start()\n"
         "        # stop the listener threads cleanly when the application quits (otherwise Qt reports\n"
         "        # \"QThread: Destroyed while thread is still running\" and the program can hang on exit)\n"
         "        QApplication.instance().aboutToQuit.connect(self.shutdown)\n\n"
         "    def shutdown (self):\n"
         "        \"\"\"Restore the standard streams and stop both listener threads.\"\"\"\n"
         "        sys.stdout, sys.stderr = sys.__stdout__, sys.__stderr__\n"
         "        for q in (self.queue_std_out, self.queue_std_err):\n"
         "            q.put(None)\n"
         "        for th in (self.thread_std_out_queue_listener, self.thread_std_err_queue_listener):\n"
         "            if th.isRunning():\n"
         "                th.quit()\n"
         "                th.wait(2000)\n\n"
         "    def stop (self):"),
    ]
    for old, new in steps:
        if t.count(old) != 1:
            raise SystemExit(f"Console.py differs from the expected version (fragment {old.strip()[:50]!r}); "
                             "apply Console_shutdown.patch by hand")
        t = t.replace(old, new)
    compile(t, path, "exec")
    shutil.copy(path, path + ".before_fix")
    open(path, "wb").write(t.replace("\n", nl).encode(enc))
    print(f"Console.py fixed (backup: {path}.before_fix)")


if __name__ == "__main__":
    main()
