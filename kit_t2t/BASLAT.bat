@echo off
setlocal
chcp 65001 >nul
title VisionC T2T
cd /d "%~dp0"
set "ADIM=%~1"
if not defined ADIM set "ADIM=hepsi"
set "D="
for %%d in (Ubuntu Ubuntu-24.04 Ubuntu-22.04 Ubuntu-20.04) do (
  if not defined D (
    wsl -d %%d -e true >nul 2>&1 && set "D=%%d"
  )
)
if not defined D goto wslyok
if not exist "%USERPROFILE%\.wslconfig" (
  > "%USERPROFILE%\.wslconfig" echo [wsl2]
  >> "%USERPROFILE%\.wslconfig" echo memory=24GB
  >> "%USERPROFILE%\.wslconfig" echo swap=8GB
  echo WSL bellek siniri 24 GB yapildi ^(.wslconfig^). WSL yeniden baslatiliyor...
  wsl --shutdown
  timeout /t 8 /nobreak >nul
)
echo Dagitim: %D%   Is: %ADIM%
echo Bu pencereyi KAPATMAYIN, bilgisayar uykuya gecmesin.
echo Sonuclar: %~dp0sonuc\T2T_SONUC.txt  ^(ilerleme: sonuc\ILERLEME.txt, hiz testi: sonuc\HIZ_TAHMINI.txt^)
wsl -d %D% --cd "%~dp0." bash t2t.sh %ADIM%
echo.
echo Betik bitti ya da durdu. Tekrar calistirirsaniz biten adimlari atlar.
pause
exit /b

:wslyok
echo WSL2 Ubuntu bulunamadi.
echo Simdi yonetici izniyle "wsl --install -d Ubuntu" calistirilacak.
echo Kurulumdan sonra bilgisayari yeniden baslatin, acilan Ubuntu penceresinde
echo kullanici adi ve sifre belirleyin, sonra BASLAT.bat dosyasina tekrar cift tiklayin.
pause
powershell -NoProfile -Command "Start-Process wsl -ArgumentList '--install','-d','Ubuntu' -Verb RunAs"
pause
