"""Start CLAuDE, checking first that this computer has what it needs.

    python start_claude.py            check, offer to install anything missing, then open CLAuDE
    python start_claude.py --check    only check, and report
    python start_claude.py --yes      install anything missing without asking
    python start_claude.py --no-cleanup   don't look for older copies of CLAuDE

Before opening CLAuDE it looks in the folder this copy is in (e.g. Downloads)
for older copies of CLAuDE, folders or zips, and offers to move each one to
the Recycle Bin or Trash. It only removes the ones you say yes to; ones you
keep aren't asked about again (they are listed in .kept_copies.txt). It never
touches this copy, or copies that are git repositories.

Normally started by double-clicking start_claude.bat (Windows),
start_claude.command (Mac) or start_claude.sh (Linux), in the folder above.

CLAuDE needs Python 3.11 or later, with the packages in pyproject.toml
(numpy, scipy, matplotlib and pillow), and tkinter for its window. This script only
uses Python's standard library, and is written so that even an older Python
can run it far enough to explain what is needed.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.join(os.path.dirname(HERE), 'pyproject.toml')
MINIMUM_PYTHON = (3, 11)
DOWNLOAD = 'https://www.python.org/downloads/'


def say(message):
    print(message)
    sys.stdout.flush()


def wait_before_closing():
    # (when started by double-clicking, keep the window open so the message can be read)
    if sys.stdin is not None and sys.stdin.isatty():
        try:
            input('\nPress Enter to close.')
        except EOFError:
            pass


def version_tuple(text):
    '''e.g. '1.24.3' -> (1, 24, 3), ignoring anything that is not a number'''
    parts = []
    for part in text.split('.'):
        digits = ''.join(ch for ch in part if ch.isdigit())
        if not digits:
            break
        parts.append(int(digits))
    return tuple(parts)


def dependencies():
    """Read the runtime dependencies from the project metadata."""
    import tomllib
    with open(PROJECT, 'rb') as file:
        return tomllib.load(file)['project']['dependencies']


def required_packages():
    """(name, minimum version) for each dependency, e.g. numpy>=1.24."""
    packages = []
    for dependency in dependencies():
        if '>=' in dependency:
            name, minimum = dependency.split('>=', 1)
            packages.append((name.strip(), version_tuple(minimum.strip())))
        else:
            packages.append((dependency, ()))
    return packages


def problems_with_packages():
    '''descriptions of the packages that are missing or too old'''
    from importlib import metadata
    problems = []
    for name, minimum in required_packages():
        try:
            installed = metadata.version(name)
        except metadata.PackageNotFoundError:
            problems.append(f'{name} is not installed')
            continue
        if version_tuple(installed) < minimum:
            problems.append(f'{name} {installed} is installed, but CLAuDE needs '
                            f'{".".join(str(n) for n in minimum)} or later')
    return problems


def ask(question, assume_yes):
    if assume_yes:
        return True
    if sys.stdin is not None and sys.stdin.isatty():
        try:
            return input(question + ' [y/n] ').strip().lower().startswith('y')
        except EOFError:
            return False
    # (no console, e.g. started with pythonw: ask in a window)
    try:
        import tkinter as tk
        from tkinter import messagebox
        root = tk.Tk()
        root.withdraw()
        answer = messagebox.askyesno('CLAuDE', question)
        root.destroy()
        return answer
    except Exception:
        return False


def install_packages():
    command = [sys.executable, '-m', 'pip', 'install', '--upgrade', *dependencies()]
    say('\nRunning: ' + ' '.join(command) + '\n')
    try:
        return subprocess.call(command) == 0
    except OSError as error:
        say(f'Could not run pip: {error}')
        return False


# --- older copies of CLAuDE beside this one (e.g. earlier downloads) ---

THIS_COPY = os.path.dirname(HERE)
# copies that were kept when asked, so they are not asked about again
KEPT = os.path.join(HERE, '.kept_copies.txt')
# files that only CLAuDE has: a folder or zip holding one of them is a copy of CLAuDE
MARKERS = ('CLAuDE.pyw', 'claude_constants.py', 'CLAuDE_model.exe')
# saved states that come with CLAuDE (anything else .npz is a saved run)
BUILT_IN_STATES = ('regression_baseline', 'check_balanced')


def is_saved_state(name):
    return name.endswith('.npz') and not name.startswith(BUILT_IN_STATES)


def has_marker(folder, depth=3):
    '''whether the folder, or one up to depth levels inside it, holds a MARKERS file'''
    try:
        entries = list(os.scandir(folder))
    except OSError:
        return False
    if any(entry.name in MARKERS for entry in entries if entry.is_file()):
        return True
    return depth > 0 and any(has_marker(entry.path, depth - 1) for entry in entries
                             if entry.is_dir(follow_symlinks=False) and entry.name not in ('__pycache__', '_internal'))


def describe_folder(folder):
    '''(date of its newest program file, total size, number of saved runs)'''
    newest, size, saved = 0, 0, 0
    for root, dirs, files in os.walk(folder):
        for name in files:
            try:
                info = os.stat(os.path.join(root, name))
            except OSError:
                continue
            size += info.st_size
            if name.endswith(('.py', '.pyw', '.exe')):
                newest = max(newest, info.st_mtime)
            saved += is_saved_state(name)
    return newest, size, saved


def describe_zip(path):
    '''(date, size, saved runs) for a zip of CLAuDE, or None if it isn't one'''
    import time
    import zipfile
    try:
        with zipfile.ZipFile(path) as archive:
            entries = archive.infolist()
    except (OSError, zipfile.BadZipFile):
        return None
    if not any(os.path.basename(entry.filename) in MARKERS for entry in entries):
        return None
    dates = [time.mktime(entry.date_time + (0, 0, -1)) for entry in entries
             if entry.filename.endswith(('.py', '.pyw', '.exe'))]
    saved = sum(is_saved_state(os.path.basename(entry.filename)) for entry in entries)
    return max(dates, default=0), os.path.getsize(path), saved


def kept_copies():
    try:
        with open(KEPT, encoding='utf-8') as file:
            return {line.strip() for line in file if line.strip()}
    except OSError:
        return set()


def older_copies():
    '''(path, date, size, saved runs) for each copy of CLAuDE in the folder this
    copy is in that is older than this one. Copies that are git repositories
    are left alone (they may hold work that is nowhere else), as are copies
    kept before'''
    this_date = describe_folder(HERE)[0]
    parent = os.path.dirname(THIS_COPY)
    kept = kept_copies()
    copies = []
    for entry in os.scandir(parent):
        if 'claude' not in entry.name.lower() or entry.path in kept:
            continue
        try:
            if os.path.samefile(entry.path, THIS_COPY):
                continue
        except OSError:
            continue
        if entry.is_dir(follow_symlinks=False):
            if os.path.exists(os.path.join(entry.path, '.git')) or not has_marker(entry.path):
                continue
            description = describe_folder(entry.path)
        elif entry.is_file() and entry.name.lower().endswith('.zip'):
            description = describe_zip(entry.path)
            if description is None:
                continue
        else:
            continue
        if description[0] < this_date:
            copies.append((entry.path,) + description)
    return sorted(copies, key=lambda copy: copy[1])


def send_to_trash(path):
    '''move a file or folder to the Recycle Bin (Windows) or Trash; False if that
    isn't possible here'''
    if sys.platform == 'win32':
        import ctypes
        from ctypes import wintypes

        class SHFILEOPSTRUCTW(ctypes.Structure):
            _fields_ = [('hwnd', wintypes.HWND), ('wFunc', wintypes.UINT),
                        ('pFrom', wintypes.LPCWSTR), ('pTo', wintypes.LPCWSTR),
                        ('fFlags', ctypes.c_ushort), ('fAnyOperationsAborted', wintypes.BOOL),
                        ('hNameMappings', ctypes.c_void_p), ('lpszProgressTitle', wintypes.LPCWSTR)]
        # delete, allowing undo (the Recycle Bin), without Windows asking again
        operation = SHFILEOPSTRUCTW(wFunc=3, pFrom=os.path.abspath(path) + '\0',
                                    fFlags=0x40 | 0x10 | 0x4 | 0x400)
        result = ctypes.windll.shell32.SHFileOperationW(ctypes.byref(operation))
        return result == 0 and not operation.fAnyOperationsAborted and not os.path.exists(path)
    if sys.platform == 'darwin':
        script = 'tell application "Finder" to delete POSIX file "%s"' % os.path.abspath(path).replace('"', '\\"')
        command = ['osascript', '-e', script]
    else:
        command = ['gio', 'trash', os.path.abspath(path)]
    try:
        subprocess.run(command, capture_output=True)
    except OSError:
        return False
    return not os.path.exists(path)


def size_text(size):
    return f'{size/1e6:.0f} MB' if size >= 1e6 else f'{max(size/1e3, 1):.0f} KB'


def saved_text(saved):
    return f'{saved} saved run' + ('' if saved == 1 else 's')


def remove_older_copies():
    '''offer to remove older copies of CLAuDE from the folder this one is in,
    asking about each one'''
    import shutil
    import time
    copies = older_copies()
    if not copies:
        return
    folder = os.path.dirname(THIS_COPY)
    bin_name = 'Recycle Bin' if sys.platform == 'win32' else 'Trash'
    say(f'\nThere {"is an older copy" if len(copies) == 1 else f"are {len(copies)} older copies"} '
        f'of CLAuDE in {folder}:')
    for path, date, size, saved in copies:
        say(f'  {os.path.basename(path)}  ({time.strftime("%d %b %Y", time.localtime(date))}, '
            f'{size_text(size)}{", with " + saved_text(saved) if saved else ""})')
    for path, date, size, saved in copies:
        name = os.path.basename(path)
        warning = f' It has {saved_text(saved)} in it.' if saved else ''
        if not ask(f'\nMove the old copy "{name}" to the {bin_name}?{warning}', False):
            with open(KEPT, 'a', encoding='utf-8') as file:
                file.write(path + '\n')
            say(f'Kept {name} (you won\'t be asked about it again).')
            continue
        if send_to_trash(path):
            say(f'Moved {name} to the {bin_name}.')
        elif ask(f'{name} could not be moved to the {bin_name}. Delete it permanently?', False):
            try:
                shutil.rmtree(path) if os.path.isdir(path) else os.remove(path)
                say(f'Deleted {name}.')
            except OSError as error:
                say(f'Could not delete {name}: {error}')


def main():
    check_only = '--check' in sys.argv
    assume_yes = '--yes' in sys.argv

    # 1. Python itself
    if sys.version_info[:2] < MINIMUM_PYTHON:
        say('CLAuDE needs Python %d.%d or later; this is Python %s.\n'
            'Download a newer Python from %s and run this again.'
            % (MINIMUM_PYTHON + (sys.version.split()[0], DOWNLOAD)))
        return 1
    say(f'Python {sys.version.split()[0]}: OK')

    # 2. tkinter (for the window): part of Python, but on some Linux systems a separate package
    try:
        import tkinter  # noqa: F401
        say('tkinter (for the window): OK')
    except ImportError:
        say('tkinter, which CLAuDE needs for its window, is missing. On Linux it is usually\n'
            'a separate package, e.g. "sudo apt install python3-tk" (Debian/Ubuntu) or\n'
            '"sudo dnf install python3-tkinter" (Fedora). Then run this again.')
        return 1

    # 3. the packages in pyproject.toml
    problems = problems_with_packages()
    if not problems:
        say('numpy, scipy, matplotlib and pillow: OK')
    else:
        say('\nSome packages CLAuDE needs are missing or too old:\n  ' + '\n  '.join(problems))
        if check_only:
            return 1
        if not ask('\nInstall or update them now (with pip)?', assume_yes):
            say('\nTo install them yourself, run uv sync from the repository root.')
            return 1
        if not install_packages() or problems_with_packages():
            say('\nThe packages could not all be installed: see the messages above. '
                'You can try again with uv sync from the repository root.')
            return 1
        say('\nPackages installed.')

    if check_only:
        say('\nEverything CLAuDE needs is here.')
        return 0

    # 4. older copies of CLAuDE beside this one (never this one), each removed only if you say so
    if '--no-cleanup' not in sys.argv:
        try:
            remove_older_copies()
        except Exception as error:
            say(f'(Could not look for older copies of CLAuDE: {error})')

    # 5. open CLAuDE (the same as double-clicking CLAuDE.pyw)
    say('\nOpening CLAuDE...')
    import runpy
    runpy.run_path(os.path.join(HERE, 'CLAuDE.pyw'), run_name='__main__')
    return 0


if __name__ == '__main__':
    try:
        status = main()
    except KeyboardInterrupt:
        status = 1
    if status:
        wait_before_closing()
    sys.exit(status)
