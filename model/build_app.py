'''Builds CLAuDE as a stand-alone Windows program, which opens the graphical
interface when double-clicked and needs nothing else installed (it includes
its own copy of Python, numpy, scipy and matplotlib).

    pip install pyinstaller
    python build_app.py

The program is written to dist/CLAuDE_model/: CLAuDE_model.exe (not CLAuDE.exe,
which would have the same name as Claude Code's claude.exe as far as Windows
is concerned), with settings.toml, the
examples folder and the maps folder (the bundled Earth maps) next to it (edit
settings.toml to change the defaults shown when it starts), and a folder of supporting files (_internal), which must stay
with it. Zip the whole CLAuDE_model folder to share it. Output from runs is saved in
that folder too.'''
import os
import shutil

import PyInstaller.__main__

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)

PyInstaller.__main__.run([
    'CLAuDE.pyw',
    '--name', 'CLAuDE_model',
    '--windowed',            # no console window
    '--icon', 'claude_icon.ico',                 # the program's icon (a globe)
    '--add-data', 'claude_icon.ico;.',           # ...and the windows' icon
    '--add-data', 'maps;maps',                   # the bundled Earth maps (also found here)
    '--onedir',              # a folder, not a single file: starts much faster
    '--noconfirm',
    '--distpath', 'dist',
    '--workpath', 'build',
])

# remove PyInstaller's working files: its 'build' folder holds an incomplete
# copy of the program, which fails if double-clicked
shutil.rmtree('build', ignore_errors=True)
if os.path.exists('CLAuDE_model.spec'):
    os.remove('CLAuDE_model.spec')

# settings next to the program, where they can be edited
app = os.path.join('dist', 'CLAuDE_model')
shutil.copy('settings.toml', app)
shutil.copytree('examples', os.path.join(app, 'examples'), dirs_exist_ok=True)
shutil.copytree('maps', os.path.join(app, 'maps'), dirs_exist_ok=True)
print(f'Built {os.path.abspath(app)}: double-click CLAuDE_model.exe to start')
