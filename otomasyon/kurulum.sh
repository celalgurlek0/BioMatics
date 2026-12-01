#!/usr/bin/env bash
# BioMatics otomasyonu için kurulum (Ubuntu / WSL / okul sunucusu).
# Hiçbir veritabanı indirilmez: veriler çalışırken UniProt API'sinden istenir.
# Kullanım: bash kurulum.sh
set -euo pipefail
cd "$(dirname "$0")"

echo "== 1/2 Python paketleri"
python3 -m pip install -q -r requirements.txt 2>/dev/null || python3 -m pip install -q --break-system-packages -r requirements.txt

echo "== 2/2 BioMatics"
if [[ ! -x bin/biomatics ]]; then
  # BioMatics kaynak kodu bu klasörün bir üstünde (reponun kökü)
  KAYNAK=..
  if [[ ! -f $KAYNAK/main_final_syntax_ok.cpp ]]; then
    echo "BioMatics kaynak kodu bulunamadı ($KAYNAK). Bu klasör BioMatics reposunun içinde olmalı." >&2
    exit 1
  fi
  mkdir -p bin
  OMP=-fopenmp
  echo 'int main(){}' | g++ -x c++ - -fopenmp -o /dev/null 2>/dev/null || OMP=""
  g++ -O3 -DNDEBUG -std=c++17 $OMP $KAYNAK/main_final_syntax_ok.cpp $KAYNAK/blosum62.cpp \
      -I$KAYNAK -o bin/biomatics
fi
echo "bin/biomatics hazır"

echo
echo "Kurulum tamam. Arayüz için: python3 app.py   (sonra tarayıcıda http://127.0.0.1:5000)"
