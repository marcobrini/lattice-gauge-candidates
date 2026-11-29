"""Replay unchanged ym1706 algorithms; redirect only output paths to this session."""
import sys
from pathlib import Path
name=sys.argv.pop(1)
s=Path('scripts/ym1706/'+name+'.py').read_text()
s=s.replace("open('verification/ym1706/saddle_certificate.json'", "open('verification/ym1718/saddle_replay.json'")
s=s.replace("open(f'verification/ym1706/alltorus_mv_N{N}.json'", "open(f'verification/ym1718/alltorus_mv_N{N}.json'")
exec(compile(s,'scripts/ym1706/'+name+'.py','exec'))
