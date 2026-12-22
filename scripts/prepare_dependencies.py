"""Optional CLI to prepare/cache an approved profile without a dataset."""
import argparse
import json
from pathlib import Path
import sys
from uuid import uuid4
PROJECT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PROJECT))
from backend.services.dependency_manager import PROFILES, DependencyManager
from backend.services.dynamic_executor import preflight, IMAGE

def main():
    parser=argparse.ArgumentParser(description='Prepare approved optional Docker dependencies; no dataset is mounted.')
    parser.add_argument('profiles',nargs='+',choices=sorted(PROFILES),help='Explicitly approve these dependency profiles')
    args=parser.parse_args()
    root=PROJECT/'data'/'dependency_checks'/uuid4().hex
    root.mkdir(parents=True)
    manager=DependencyManager(IMAGE,preflight(),args.profiles,root)
    print('Build logs:',root,flush=True)
    image=manager.ensure(set(args.profiles),lambda p:print('Preparing:',', '.join(p),flush=True))
    (root/'environment.json').write_text(json.dumps(manager.records,indent=2),encoding='utf-8')
    print('Ready:',image)
    print('Profiles and package versions are recorded in',root)
if __name__=='__main__':main()
