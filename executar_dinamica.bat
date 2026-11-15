@echo off
rem =============================================================================
rem executar_dinamica.bat - Constroi a imagem Docker (se preciso) e roda uma
rem dinamica molecular completa, sem precisar abrir o PowerShell.
rem
rem Uso (pelo cmd.exe; duplo-clique roda com os valores padrao, 1 ns de
rem producao, pedindo o .pdb da pasta atual):
rem   executar_dinamica.bat -Pdb 1AKI
rem   executar_dinamica.bat -Pdb 1AKI -MdNs 10
rem   executar_dinamica.bat -Pdb 3HTB -Ligante JZ4 -LiganteCarga 0
rem   executar_dinamica.bat -Pdb 1AKI -SemGpu
rem   executar_dinamica.bat -Pdb 1AKI -Reconstruir
rem
rem So chama o executar_dinamica.ps1 deste mesmo diretorio (-ExecutionPolicy
rem Bypass evita o erro "a execucao de scripts foi desabilitada" sem mudar a
rem politica de execucao do PowerShell no resto do sistema).
rem =============================================================================
setlocal

where powershell >nul 2>nul
if errorlevel 1 (
    echo ERRO: PowerShell nao encontrado no PATH.
    pause
    exit /b 1
)

powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0executar_dinamica.ps1" %*
set "CODIGO=%ERRORLEVEL%"

if not "%CODIGO%"=="0" (
    echo.
    echo O executar_dinamica.ps1 terminou com erro ^(codigo %CODIGO%^).
    pause
)

endlocal
exit /b %CODIGO%
