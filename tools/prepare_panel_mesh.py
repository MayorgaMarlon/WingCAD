"""Headless worker for the generic CAD panel mesh tab."""
import argparse
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from app.application import AeroApplication
from core.panel_mesh import build, save

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('project')
    parser.add_argument('output')
    parser.add_argument('--resolution', choices=['coarse','medium','fine'], default='coarse')
    args = parser.parse_args()
    document = AeroApplication().abrir_proyecto(args.project)
    print(save(build(document,args.resolution),args.output), flush=True)
