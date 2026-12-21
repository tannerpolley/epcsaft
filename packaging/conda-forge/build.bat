@echo off
"%PYTHON%" -m pip install .\engine --no-deps --no-build-isolation
if errorlevel 1 exit /b 1
"%PYTHON%" -B "%RECIPE_DIR%\licenses.py"
if errorlevel 1 exit /b 1
if defined EPCSAFT_QUALIFICATION_EVIDENCE "%PYTHON%" "%RECIPE_DIR%\qualification\prepare.py"
if errorlevel 1 exit /b 1
