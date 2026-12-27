@echo off
rem Jesli Blender jest gdzie indziej, popraw te linie:
set "BLENDER=C:\Program Files\Blender Foundation\Blender 4.5\blender.exe"
if not exist "%BLENDER%" (echo Nie znaleziono Blendera. Popraw sciezke w BUDUJ.bat & pause & exit /b 1)
set "PY="
for /d %%d in ("%BLENDER%\..\*") do if exist "%%d\python\bin\python.exe" set "PY=%%d\python\bin\python.exe"
if not defined PY (echo Nie znaleziono Pythona w folderze Blendera & pause & exit /b 1)
"%PY%" "%~dp0buduj.py" "%BLENDER%"
if "%1"=="" pause
