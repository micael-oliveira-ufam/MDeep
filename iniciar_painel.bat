@echo off
rem =============================================================================
rem iniciar_painel.bat - Constroi (se preciso) e sobe o painel web da dinamica
rem molecular em http://localhost:8787, sem precisar abrir o PowerShell.
rem
rem Uso (duplo-clique, ou pelo cmd.exe):
rem   iniciar_painel.bat                 -> usa a porta 8787
rem   iniciar_painel.bat -Porta 9000      -> outra porta
rem   iniciar_painel.bat -Reconstruir     -> forca rebuild das imagens
rem
rem So chama o iniciar_painel.ps1 deste mesmo diretorio (-ExecutionPolicy
rem Bypass evita o erro "a execucao de scripts foi desabilitada" sem precisar
rem mudar a politica de execucao do PowerShell no resto do sistema).
rem =============================================================================
setlocal

where powershell >nul 2>nul
if errorlevel 1 (
    echo ERRO: PowerShell nao encontrado no PATH.
    pause
    exit /b 1
)

powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0iniciar_painel.ps1" %*
set "CODIGO=%ERRORLEVEL%"

if not "%CODIGO%"=="0" (
    echo.
    echo O iniciar_painel.ps1 terminou com erro ^(codigo %CODIGO%^).
    pause
)

endlocal
exit /b %CODIGO%
