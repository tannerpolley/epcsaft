@echo on
setlocal
rem Conda Ceres imports glog, SPQR and CHOLMOD. Build the wheel's pinned
rem minimal static Ceres in the same staging prefix as the Engine.
call "%RECIPE_DIR%\build-env.bat"
"%BUILD_PREFIX%\python.exe" "%RECIPE_DIR%\build-jobs.py" ceres > jobs.txt
if errorlevel 1 exit /b 1
set /p JOBS=<jobs.txt
cmake -S ceres-source -B ceres-build -G Ninja -DCMAKE_BUILD_TYPE=Release ^
  "-DCMAKE_PREFIX_PATH=%LIBRARY_PREFIX%" "-DCMAKE_INSTALL_PREFIX=%LIBRARY_PREFIX%" ^
  -DBUILD_SHARED_LIBS=OFF -DSUITESPARSE=OFF -DLAPACK=OFF -DMINIGLOG=ON ^
  -DGFLAGS=OFF -DEIGENSPARSE=ON -DUSE_CUDA=OFF -DBUILD_TESTING=OFF -DBUILD_EXAMPLES=OFF
if errorlevel 1 exit /b 1
cmake --build ceres-build --parallel %JOBS% --target install
if errorlevel 1 exit /b 1
endlocal
call "%RECIPE_DIR%\build-native.bat"
if errorlevel 1 exit /b 1
