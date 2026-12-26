@echo off
rem Reproduces the discovery of the gamma 36.903101 number (Windows, gcc from WinLibs or MSYS2).
cd /d "%~dp0\.."
gcc -O3 -march=native -fopenmp src\collatz_gamma_mt.c -o collatz_gamma_mt.exe -lm
if errorlevel 1 ( echo Compilation error & pause & exit /b 1 )
collatz_gamma_mt.exe 8000000 3100 0 7 16 0 seeds\semiA1500.txt minima_A8M.txt
python verify.py
pause
