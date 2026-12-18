@echo off
pushd "%~dp0kernel"
..\bin\makeelems.exe elemkrnl elemlist
popd
