"""
open_help.py - open a local help page (or other file) in the browser, on Windows, Linux and WSL.

QDesktopServices.openUrl(QUrl.fromLocalFile("./help_X.html")) works on Windows, but under WSL there is usually no
Linux browser that can show a window, and the relative path gives an invalid link (file:./help_X.html). Under
WSL, open_help converts the path to a Windows path (wslpath -w) and opens it with explorer.exe, i.e. in the
default Windows browser; elsewhere it uses Qt with an absolute path.
"""
import os
import platform
import shutil
import subprocess

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices


def is_wsl():
    return bool(os.environ.get("WSL_DISTRO_NAME")) or "microsoft" in platform.uname().release.lower()


def open_help(path):
    p = os.path.abspath(path)
    if not os.path.exists(p):
        print(f"help file not found: {p}")
        return False
    if is_wsl():
        explorer = shutil.which("explorer.exe") or "/mnt/c/Windows/explorer.exe"
        try:
            win = subprocess.check_output(["wslpath", "-w", p], text=True).strip()
            subprocess.Popen([explorer, win], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            return True
        except (OSError, subprocess.CalledProcessError) as e:
            print(f"could not open {p} with the Windows browser ({e}); trying Qt")
    return QDesktopServices.openUrl(QUrl.fromLocalFile(p))
