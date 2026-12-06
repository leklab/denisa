@echo off
cd /d "%~dp0"
py -3 make_sgcb_9c3c_defattr.py --xlsx "..\sgca_sgcb_cdhl_funnel\inputs\JCI168156.sdt1-6.xlsx" --cif "..\sgca_sgcb_cdhl_funnel\inputs\9C3C.cif" --out results
if errorlevel 1 pause
