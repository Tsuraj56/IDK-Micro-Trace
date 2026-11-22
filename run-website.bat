@echo off
setlocal EnableExtensions
rem ============================================================================
rem  MICRO-TRACE 3D website launcher
rem
rem    run-website.bat          production build (fastest, smooth): http://127.0.0.1:4173
rem    run-website.bat dev      live-reload dev server (slower):     http://localhost:5173
rem    run-website.bat help     show this help
rem
rem  Starts the FastAPI simulator backend (port 8000) in its own window, then the
rem  website in this window. Close both windows (or press Ctrl+C) to stop.
rem ============================================================================

set "ROOT=%~dp0"
set "ROOT=%ROOT:~0,-1%"
set "PY=%ROOT%\micro_trace\.venv\Scripts\python.exe"
set "WEB=%ROOT%\web"
set "BUNDLE=%ROOT%\micro_trace\reports\webapp\simulator_bundle.joblib"
set "MODE=%~1"

if /i "%MODE%"=="help" goto :help
if /i "%MODE%"=="-h" goto :help
if /i "%MODE%"=="/?" goto :help

echo.
echo  MICRO-TRACE  ^|  3D research website
echo  ------------------------------------

rem ---- 1. check the tools ----------------------------------------------------
if not exist "%PY%" (
  echo  [error] Python virtual environment not found:
  echo          %PY%
  echo          Create it first, then run this file again.
  goto :fail
)
where node >nul 2>nul
if errorlevel 1 (
  echo  [error] Node.js is not installed or not on PATH. Install Node 22 or newer.
  goto :fail
)

rem ---- 2. Python packages for the API ----------------------------------------
"%PY%" -c "import fastapi, uvicorn" >nul 2>nul
if errorlevel 1 (
  echo  [setup] Installing FastAPI and uvicorn into the project venv...
  "%PY%" -m pip install --quiet "fastapi==0.115.6" "uvicorn==0.32.1" "httpx==0.28.1"
  if errorlevel 1 ( echo  [error] pip install failed. & goto :fail )
)

rem ---- 3. simulator bundle (development participants only) --------------------
if not exist "%BUNDLE%" (
  echo  [setup] Building the simulator bundle from the development partition.
  echo          This refits the 5 fold models and takes a few minutes, once.
  pushd "%ROOT%"
  set "PYTHONPATH=%ROOT%\micro_trace\src"
  "%PY%" -m micro_trace.webapp.export
  if errorlevel 1 ( popd & echo  [error] Export failed. & goto :fail )
  popd
)

rem ---- 4. web dependencies ----------------------------------------------------
if not exist "%WEB%\node_modules" (
  echo  [setup] Installing website dependencies ^(npm install^)...
  pushd "%WEB%"
  call npm install --no-audit --no-fund
  if errorlevel 1 ( popd & echo  [error] npm install failed. & goto :fail )
  popd
)

rem ---- 5. API in its own window -----------------------------------------------
netstat -ano | findstr /r /c:":8000 .*LISTENING" >nul 2>nul
if errorlevel 1 (
  echo  [start] Simulator API on http://127.0.0.1:8000  ^(separate window^)
  start "MICRO-TRACE API (close to stop)" /d "%ROOT%" cmd /k ""%PY%" -m uvicorn micro_trace.webapp.api:app --app-dir micro_trace/src --host 127.0.0.1 --port 8000"
) else (
  echo  [ok]    Simulator API already running on port 8000
)

rem ---- 6. the website ------------------------------------------------------------
pushd "%WEB%"
if /i "%MODE%"=="dev" (
  echo  [start] Dev server on http://localhost:5173  ^(Ctrl+C to stop^)
  start "" /min powershell -NoProfile -Command "Start-Sleep 4; Start-Process 'http://localhost:5173/'"
  call npx vite --port 5173 --strictPort
) else (
  echo  [build] Building the production site...
  call npx vite build
  if errorlevel 1 ( popd & echo  [error] Build failed. & goto :fail )
  echo  [start] Website on http://127.0.0.1:4173  ^(Ctrl+C to stop^)
  start "" /min powershell -NoProfile -Command "Start-Sleep 3; Start-Process 'http://127.0.0.1:4173/'"
  call npx vite preview --port 4173 --strictPort --host 127.0.0.1
)
popd
goto :eof

:help
echo.
echo  run-website.bat          production build, opens http://127.0.0.1:4173 (recommended)
echo  run-website.bat dev      dev server with live reload, opens http://localhost:5173
echo.
echo  The simulator API runs on http://127.0.0.1:8000 in a separate window.
echo  Without it the site still works; the simulator shows stored results only.
goto :eof

:fail
echo.
pause
exit /b 1
