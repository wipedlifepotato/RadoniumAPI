@echo off
setlocal
pushd "%~dp0"
echo Starting RadoniumAPI with optional AiZynthFinder...
docker compose --profile ai up --build --remove-orphans
set "EXIT_CODE=%ERRORLEVEL%"
popd
if not "%EXIT_CODE%"=="0" (
  echo.
  echo Docker AI startup failed with exit code %EXIT_CODE%.
  echo Run this command to inspect the build log:
  echo docker compose --profile ai build --no-cache aizynthfinder
)
pause
exit /b %EXIT_CODE%
pause
