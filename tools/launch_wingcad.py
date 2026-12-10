"""Windowless launcher with a separate log for each application session."""
import datetime
import os
from pathlib import Path
import sys
import traceback

root = Path(__file__).resolve().parents[1]
os.chdir(root)
sys.path.insert(0, str(root))
logs = root / 'exports' / 'launcher'
logs.mkdir(parents=True, exist_ok=True)
log = logs / (datetime.datetime.now().strftime('%Y%m%d_%H%M%S') + f'_{os.getpid()}.log')
with log.open('w', encoding='utf-8', buffering=1) as stream:
    sys.stdout = sys.stderr = stream
    print('WingCAD startup:', sys.argv)
    try:
        from main import main
        result = main()
    except Exception:
        traceback.print_exc()
        import ctypes
        ctypes.windll.user32.MessageBoxW(None, f'WingCAD could not start. Details:\n{log}', 'WingCAD', 16)
        result = 1
    raise SystemExit(result)
