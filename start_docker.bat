@echo off
setlocal
pushd "%~dp0"
docker compose up --build
set "EXIT_CODE=%ERRORLEVEL%"
popd
exit /b %EXIT_CODE%
