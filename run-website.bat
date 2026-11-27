@echo off
setlocal EnableExtensions
rem ============================================================================
rem  MICRO-TRACE 3D website & ML backend launcher
rem
rem    run-website.bat          production build + unified server: http://127.0.0.1:8000
rem    run-website.bat dev      live-reload dev server (slower):  http://localhost:5173
rem    run-website.bat help     show this help
rem
rem  In default mode, builds web/dist and starts a single FastAPI/Uvicorn server
rem  on port 8000 serving both the frontend and all ML /api/* endpoints.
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

rem ---- 5. API & website --------------------------------------------------------
if /i "%MODE%"=="dev" (
  netstat -ano | findstr /r /c:":8000 .*LISTENING" >nul 2>nul
  if errorlevel 1 (
    echo  [start] Backend API on http://127.0.0.1:8000  ^(separate window^)
    start "MICRO-TRACE API (close to stop)" /d "%ROOT%" cmd /k ""%PY%" -m uvicorn micro_trace.webapp.api:app --app-dir micro_trace/src --host 127.0.0.1 --port 8000"
  ) else (
    echo  [ok]    Backend API already running on port 8000
  )
  pushd "%WEB%"
  echo  [start] Dev server on http://localhost:5173  ^(Ctrl+C to stop^)
  start "" /min powershell -NoProfile -Command "Start-Sleep 4; Start-Process 'http://localhost:5173/'"
  call npx vite --port 5173 --strictPort
  popd
) else (
  pushd "%WEB%"
  echo  [build] Building the production site into web\dist...
  call npx vite build
  if errorlevel 1 ( popd & echo  [error] Build failed. & goto :fail )
  popd
  echo  [start] Unified backend ^(frontend + ML models^) on http://127.0.0.1:8000  ^(Ctrl+C to stop^)
  echo          API docs: http://127.0.0.1:8000/docs
  start "" /min powershell -NoProfile -Command "Start-Sleep 3; Start-Process 'http://127.0.0.1:8000/'"
  pushd "%ROOT%"
  "%PY%" -m uvicorn micro_trace.webapp.api:app --app-dir micro_trace/src --host 127.0.0.1 --port 8000
  popd
)
goto :eof

:help
echo.
echo  run-website.bat          production build + unified server at http://127.0.0.1:8000 (recommended)
echo  run-website.bat dev      dev server (http://localhost:5173) + API (http://127.0.0.1:8000)
echo.
echo  In default mode, FastAPI/Uvicorn serves both the frontend and all /api/* ML endpoints on port 8000.
goto :eof

:fail
echo.
pause
exit /b 1
