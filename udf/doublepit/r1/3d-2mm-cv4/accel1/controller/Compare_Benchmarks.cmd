@echo off
setlocal DisableDelayedExpansion
cd /d "%~dp0"
set "OPENBLAS_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
if not exist runtime\python.exe (echo Extract the entire ZIP first. & pause & exit /b 2)
runtime\python.exe -B -X utf8 benchmark.py compare %*
set "rc=%errorlevel%"
if not "%rc%"=="0" echo Benchmark operation failed. Check the console.
pause
exit /b %rc%
