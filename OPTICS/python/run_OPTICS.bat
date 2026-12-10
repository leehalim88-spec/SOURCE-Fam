@echo off
chcp 65001 >nul
title MEBS OPTICS (GUI v2) - Python
cd /d "%~dp0"

echo ================================================================
echo  MEBS OPTICS (GUI v2) - Python
echo ================================================================
echo.

set PY=
where py >nul 2>nul && set PY=py -3
if "%PY%"=="" (where python >nul 2>nul && set PY=python)
if "%PY%"=="" (
  echo [오류] Python 이 설치되어 있지 않습니다.
  echo         https://www.python.org/downloads/ 에서 설치하세요.
  echo         설치 시 "Add python.exe to PATH" 를 꼭 체크하세요.
  echo.
  pause
  exit /b 1
)

%PY% "OPTICS_App.py"

echo.
echo 프로그램이 종료되었습니다.
pause
