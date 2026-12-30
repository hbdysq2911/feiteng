"""Generate ASCII Windows entry points without assuming an installed Python."""
from pathlib import Path
import sys
def write(d):
 for name,args in {'Server_GUI':'launch.py new','Server_Resume':'launch.py resume','Local_GUI':'launch.py new --local','Local_Resume':'launch.py resume --local','Pause':'launch.py pause','Verify_Restart':'launch.py verify','Check_Installation':'launch.py check','Rebuild_CSV':'launch.py csv','Review':'review.py','Export_Wall':'export_wall.py','Select_Run':'select_run.py','Restore_Checkpoint':'restore.py'}.items():
  text=f'''@echo off
setlocal DisableDelayedExpansion
cd /d "%~dp0"
set "OPENBLAS_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
if not exist runtime\\python.exe (echo Extract the entire ZIP first. & pause & exit /b 2)
runtime\\python.exe -B -X utf8 {args} %*
set "rc=%errorlevel%"
if not "%rc%"=="0" echo Operation failed. Check the console, events.jsonl and session transcript.
pause
exit /b %rc%
'''
  (d/(name+'.cmd')).write_bytes(text.replace('\n','\r\n').encode('ascii'))
if __name__=='__main__':write(Path(__file__).resolve().parent)
