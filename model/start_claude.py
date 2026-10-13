"""Start CLAuDE, checking first that this computer has what it needs.

    python start_claude.py            check, offer to install anything missing, then open CLAuDE
    python start_claude.py --check    only check, and report
    python start_claude.py --yes      install anything missing without asking

Normally started by double-clicking start_claude.bat (Windows),
start_claude.command (Mac) or start_claude.sh (Linux), in the folder above.

CLAuDE needs Python 3.11 or later, with the packages in requirements.txt
(numpy, scipy and matplotlib), and tkinter for its window. This script only
uses Python's standard library, and is written so that even an older Python
can run it far enough to explain what is needed.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REQUIREMENTS = os.path.join(HERE, 'requirements.txt')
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


def required_packages():
    '''(name, minimum version) for each line like "numpy>=1.24" in requirements.txt'''
    packages = []
    with open(REQUIREMENTS) as file:
        for line in file:
            line = line.split('#')[0].strip()
            if not line:
                continue
            if '>=' in line:
                name, minimum = line.split('>=', 1)
                packages.append((name.strip(), version_tuple(minimum.strip())))
            else:
                packages.append((line, ()))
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
    command = [sys.executable, '-m', 'pip', 'install', '--upgrade', '-r', REQUIREMENTS]
    say('\nRunning: ' + ' '.join(command) + '\n')
    try:
        return subprocess.call(command) == 0
    except OSError as error:
        say(f'Could not run pip: {error}')
        return False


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

    # 3. the packages in requirements.txt
    problems = problems_with_packages()
    if not problems:
        say('numpy, scipy and matplotlib: OK')
    else:
        say('\nSome packages CLAuDE needs are missing or too old:\n  ' + '\n  '.join(problems))
        if check_only:
            return 1
        if not ask('\nInstall or update them now (with pip)?', assume_yes):
            say(f'\nTo install them yourself: {sys.executable} -m pip install -r "{REQUIREMENTS}"')
            return 1
        if not install_packages() or problems_with_packages():
            say('\nThe packages could not all be installed: see the messages above. '
                f'You can try yourself with:\n  {sys.executable} -m pip install -r "{REQUIREMENTS}"')
            return 1
        say('\nPackages installed.')

    if check_only:
        say('\nEverything CLAuDE needs is here.')
        return 0

    # 4. open CLAuDE (the same as double-clicking CLAuDE.pyw)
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
