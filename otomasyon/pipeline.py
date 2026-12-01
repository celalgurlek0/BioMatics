"""
BioMatics otomasyon hattı (pipeline).

Elle yapılan işi sırayla yapar. Hiçbir veritabanı indirilmez; her şey
UniProt'un herkese açık API'sinden (rest.uniprot.org) o anda istenir.

  1. Sorgu proteinin UniProt kimliğini oku (örn. P68871)
  2. Proteinin kendisini UniProt'tan getir
  3. Akraba adaylarını belirle:
       - UniRef kümesi: UniProt'un önceden yaptığı benzerlik gruplaması (%50, %90, %100)
       - ya da kullanıcının yazdığı bir UniProt sorgusu (gen adı, aile, organizma...)
  4. Adayların dizilerini getir (sayfa sayfa)
  5. Her adayı sorguyla ikili hizala (gerçek BLOSUM62), benzerlik yüzdesini hesapla
  6. Süz: kendisi, kopyalar, tanınmayan harfler, uzunluk, en az benzerlik, en fazla N dizi
  7. Her çalıştırma için ayrı bir klasör aç, input.fasta'yı yaz (sorgu en başta)
  8. BioMatics'i o klasörde çalıştır
  9. Ne yapıldığını rapor.json ve rapor.txt olarak kaydet

Komut satırından kullanım:
  python3 pipeline.py P68871
  python3 pipeline.py P68871 --kume 90 --max-dizi 30
  python3 pipeline.py P68871 --sorgu "family:globin AND organism_id:9606"
  python3 pipeline.py --help
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
from datetime import datetime

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

import uniprot

BURADA = os.path.dirname(os.path.abspath(__file__))

# Varsayılan ayarlar. Hepsi komut satırından ya da arayüzden değiştirilebilir.
VARSAYILAN = {
    "biomatics": os.path.join(BURADA, "bin", "biomatics"),
    "runs_dir": os.path.join(BURADA, "runs"),
    "arama": "uniref50",        # uniref50, uniref90, uniref100 ya da sorgu
    "ozel_sorgu": "",           # arama == "sorgu" ise kullanılan UniProt sorgusu
    "sadece_incelenmis": True,  # sadece Swiss-Prot (uzmanların kontrol ettiği) kayıtlar
    "max_aday": 500,            # UniProt'tan en fazla kaç aday istenecek
    "min_benzerlik": 30.0,      # yüzde; sorguya bundan az benzeyenler atılır
    "max_dizi": 20,             # BioMatics yavaş; sorgu hariç en fazla bu kadar akraba
    "min_uzunluk_orani": 0.5,   # sorgunun yarısından kısa diziler atılır
    "max_uzunluk_orani": 2.0,   # sorgunun iki katından uzun diziler atılır
    "cpu": os.cpu_count() or 1,
    "biomatics_calistir": True,
    "biomatics_zaman_asimi": 3600,
}

# BioMatics'in tanıdığı 20 amino asit. X, U, B, Z gibi harfler tanınmıyor.
STANDART_HARFLER = set("ACDEFGHIKLMNPQRSTVWY")

ADIMLAR = [
    ("oku", "Sorgu okunuyor"),
    ("getir", "Sorgu proteini UniProt'tan getiriliyor"),
    ("kume", "Akraba grubu belirleniyor"),
    ("cek", "Adaylar UniProt'tan çekiliyor"),
    ("benzerlik", "Benzerlik hesaplanıyor"),
    ("suz", "Adaylar süzülüyor"),
    ("yaz", "input.fasta hazırlanıyor"),
    ("biomatics", "BioMatics hizalıyor"),
    ("rapor", "Rapor yazılıyor"),
]


class HatDurumu:
    """Çalıştırmanın durumunu durum.json dosyasında tutar. Arayüz bu dosyayı okuyarak ilerlemeyi gösterir."""

    def __init__(self, klasor):
        self.yol = os.path.join(klasor, "durum.json")
        self.veri = {
            "durum": "bekliyor",  # bekliyor, calisiyor, bitti, hata
            "adimlar": [{"kod": k, "ad": a, "durum": "bekliyor", "not": ""} for k, a in ADIMLAR],
            "hata": None, "baslangic": None, "bitis": None,
        }
        self.kaydet()

    def kaydet(self):
        gecici = self.yol + ".tmp"
        with open(gecici, "w", encoding="utf-8") as f:
            json.dump(self.veri, f, ensure_ascii=False, indent=2)
        os.replace(gecici, self.yol)  # yarım yazılmış dosya okunmasın diye

    def adim(self, kod, durum, not_=""):
        for a in self.veri["adimlar"]:
            if a["kod"] == kod:
                a["durum"] = durum
                if not_:
                    a["not"] = not_
        self.kaydet()


# ---------------------------------------------------------------- 1. oku

def kimligi_oku(metin):
    """Kullanıcının yazdığından UniProt kimliğini çıkarır. Kabul edilenler:
       P68871
       >sp|P68871|HBB_HUMAN ...   (UniProt'tan kopyalanmış FASTA)"""
    metin = metin.strip().lstrip("﻿")
    if not metin:
        raise ValueError("Bir UniProt kimliği girin (örneğin P68871).")
    ilk = metin.splitlines()[0].strip()
    if ilk.startswith(">"):
        parcalar = ilk[1:].split("|")
        aday = parcalar[1] if len(parcalar) >= 3 and parcalar[0] in ("sp", "tr") else ilk[1:].split()[0]
    else:
        aday = ilk.split()[0]
    aday = aday.strip().upper()
    if not uniprot.kimlik_mi(aday):
        raise ValueError(f"'{aday[:30]}' bir UniProt kimliğine benzemiyor. Örnek: P68871. "
                         "Kimliği uniprot.org'da proteini aratarak bulabilirsiniz.")
    return aday


# ---------------------------------------------------------------- 3. akraba grubu

def aday_sorgusu(istemci, kimlik, ayar):
    """UniProt'a gönderilecek arama sorgusunu ve insanların okuyacağı açıklamasını döndürür."""
    if ayar["arama"] == "sorgu":
        sorgu = ayar["ozel_sorgu"].strip()
        if not sorgu:
            raise ValueError("Özel sorgu seçildi ama sorgu boş.")
        aciklama = f"özel sorgu: {sorgu}"
        kume = None
    else:
        seviye = int(ayar["arama"].replace("uniref", ""))
        kume, boyut = istemci.uniref_kumesi(kimlik, seviye)
        sorgu = f"uniref_cluster_{seviye}:{kume}"
        aciklama = f"{kume} ({boyut} üye)" if boyut is not None else kume
    if ayar["sadece_incelenmis"]:
        sorgu = f"({sorgu}) AND reviewed:true"
    return sorgu, aciklama, kume


# ---------------------------------------------------------------- 5. benzerlik

def hizalayici():
    """Gerçek BLOSUM62 ile yerel (lokal) ikili hizalama. Boşluk açma -10, uzatma -0,5
    (BLAST ile aynı değerler)."""
    h = PairwiseAligner()
    h.mode = "local"
    h.substitution_matrix = substitution_matrices.load("BLOSUM62")
    h.open_gap_score = -10
    h.extend_gap_score = -0.5
    return h


def benzerlik(h, sorgu, dizi):
    """İki diziyi hizalar. Döndürür: (puan, benzerlik yüzdesi).
    Benzerlik = hizalamada aynı harfin denk geldiği pozisyon sayısı / sorgu uzunluğu."""
    try:
        hiza = h.align(sorgu, dizi)[0]
    except (ValueError, OverflowError):
        return 0.0, 0.0
    ayni = 0
    for (a1, a2), (b1, b2) in zip(*hiza.aligned):
        ayni += sum(x == y for x, y in zip(sorgu[a1:a2], dizi[b1:b2]))
    return float(hiza.score), 100.0 * ayni / len(sorgu)


# ---------------------------------------------------------------- 6. süz

def suz(adaylar, sorgu_kimlik, sorgu_dizi, ayar):
    """Her adaya 'seçildi' ya da elenme nedenini yazar, seçilenleri döndürür.
    Adaylar benzerliğe göre büyükten küçüğe sıralı gelmeli."""
    L = len(sorgu_dizi)
    gorulen = {sorgu_dizi}
    secilenler = []
    for a in adaylar:
        d = a["dizi"]
        if a["kimlik"] == sorgu_kimlik:
            a["durum"] = "sorgunun kendisi"
        elif d in gorulen:
            a["durum"] = "aynı dizi zaten var"
        elif set(d) - STANDART_HARFLER:
            a["durum"] = f"tanınmayan harf: {''.join(sorted(set(d) - STANDART_HARFLER))}"
        elif len(d) < ayar["min_uzunluk_orani"] * L:
            a["durum"] = "çok kısa"
        elif len(d) > ayar["max_uzunluk_orani"] * L:
            a["durum"] = "çok uzun"
        elif a["benzerlik"] < ayar["min_benzerlik"]:
            a["durum"] = "benzerlik düşük"
        elif len(secilenler) >= ayar["max_dizi"]:
            a["durum"] = "sınır doldu"
        else:
            a["durum"] = "seçildi"
            gorulen.add(d)
            secilenler.append((a["kimlik"], d))
    return secilenler


# ---------------------------------------------------------------- 7. yaz

def fasta_yaz(yol, kayitlar, satir=60):
    with open(yol, "w") as f:
        for ad, dizi in kayitlar:
            f.write(f">{ad}\n")
            for i in range(0, len(dizi), satir):
                f.write(dizi[i:i + satir] + "\n")


def yeni_klasor(ayar, ad):
    """Her çalıştırma kendi klasöründe olur. BioMatics hep aynı adla dosya
    yazdığı için iki iş aynı klasörde çalışırsa birbirini ezer."""
    zaman = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    temel = os.path.join(ayar["runs_dir"], f"{zaman}_{re.sub(r'[^A-Za-z0-9_-]', '_', ad)[:30]}")
    os.makedirs(ayar["runs_dir"], exist_ok=True)
    klasor, n = temel, 1
    while True:
        try:
            os.makedirs(klasor)  # aynı saniyede başlayan iki iş çakışmasın
            return klasor
        except FileExistsError:
            n += 1
            klasor = f"{temel}_{n}"


# ---------------------------------------------------------------- 8. BioMatics

def biomatics_calistir(klasor, ayar):
    """BioMatics input.fasta'yı bulunduğu klasörde aradığı için onu iş klasörünün içinde çalıştırıyoruz."""
    exe = ayar["biomatics"]
    if not os.path.isfile(exe):
        raise RuntimeError(f"BioMatics bulunamadı: {exe}. README'deki kurulum adımına bakın.")
    ortam = dict(os.environ, OMP_NUM_THREADS=str(ayar["cpu"]))
    with open(os.path.join(klasor, "biomatics_konsol.txt"), "w") as log:
        sonuc = subprocess.run([exe], cwd=klasor, stdout=log, stderr=subprocess.STDOUT,
                               env=ortam, timeout=ayar["biomatics_zaman_asimi"])
    if sonuc.returncode != 0:
        raise RuntimeError("BioMatics hata ile bitti. Ayrıntı: biomatics_konsol.txt")
    hizalama = os.path.join(klasor, "final_msa.fasta")
    if not os.path.isfile(hizalama):
        raise RuntimeError("BioMatics çalıştı ama final_msa.fasta üretmedi.")
    return hizalama


def hizalamayi_dogrula(hizalama, girdiler):
    """Hizalamadaki her satırdan boşlukları silince girdideki dizi aynen geri gelmeli."""
    cikti = {r.id: str(r.seq) for r in SeqIO.parse(hizalama, "fasta")}
    sorunlar = []
    for ad, dizi in girdiler:
        if ad not in cikti:
            sorunlar.append(f"{ad} çıktıda yok")
        elif cikti[ad].replace("-", "") != dizi:
            sorunlar.append(f"{ad} dizisi değişmiş")
    return sorunlar


def sorguyu_basa_al(hizalama, sorgu_ad):
    """BioMatics çıktının sırasını karıştırıyor; sorguyu en başa alan bir kopya yazıyoruz."""
    kayitlar = [(r.id, str(r.seq)) for r in SeqIO.parse(hizalama, "fasta")]
    kayitlar.sort(key=lambda k: k[0] != sorgu_ad)
    yol = os.path.join(os.path.dirname(hizalama), "hizalama_sorgu_basta.fasta")
    with open(yol, "w") as f:
        for ad, dizi in kayitlar:
            f.write(f">{ad}\n{dizi}\n")
    return yol


# ---------------------------------------------------------------- 9. rapor

def rapor_yaz(klasor, rapor):
    with open(os.path.join(klasor, "rapor.json"), "w", encoding="utf-8") as f:
        json.dump(rapor, f, ensure_ascii=False, indent=2)
    a, s, q = rapor["ayarlar"], rapor["sayilar"], rapor["sorgu"]
    satirlar = [
        "BioMatics otomasyon raporu",
        "==========================",
        f"Tarih             : {rapor['tarih']}",
        f"Sorgu             : {q.get('kimlik', '')} {q.get('ad', '')} ({q.get('uzunluk', '?')} harf)",
        f"Kaynak            : UniProt REST API, sürüm {rapor.get('uniprot_surumu') or 'bilinmiyor'}",
        f"Akraba grubu      : {rapor.get('grup', '')}",
        f"UniProt sorgusu   : {rapor.get('uniprot_sorgusu', '')}",
        f"Sadece incelenmiş : {'evet' if a['sadece_incelenmis'] else 'hayır'}",
        f"En az benzerlik   : %{a['min_benzerlik']:g}",
        f"Uzunluk aralığı   : sorgunun {a['min_uzunluk_orani']:g} ile {a['max_uzunluk_orani']:g} katı",
        f"En fazla dizi     : {a['max_dizi']}",
        "",
        f"UniProt'tan gelen : {s['aday']} aday",
        f"Seçilen akraba    : {s['secilen']}",
        f"BioMatics'e giden : {s['secilen'] + 1} dizi (sorgu dahil)",
        f"UniProt isteği    : {s.get('istek', 0)}",
        "",
        "Süreler (saniye):",
    ]
    for k, v in rapor["sureler"].items():
        satirlar.append(f"  {k:<10} {v:.1f}")
    if rapor.get("dogrulama"):
        satirlar += ["", "Doğrulama sorunları:"] + [f"  - {x}" for x in rapor["dogrulama"]]
    if rapor.get("hata"):
        satirlar += ["", f"HATA: {rapor['hata']}"]
    satirlar += ["", "Veri kaynağı: UniProt Consortium, CC BY 4.0 (https://www.uniprot.org)"]
    with open(os.path.join(klasor, "rapor.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(satirlar) + "\n")


# ---------------------------------------------------------------- hepsini birleştir

def hatti_calistir(metin, ayar=None, klasor=None, istemci=None):
    """Bütün adımları sırayla çalıştırır. Hata olursa durum.json'a ve rapora yazar, sonra hatayı iletir."""
    ayar = {**VARSAYILAN, **(ayar or {})}
    kimlik = kimligi_oku(metin)
    if ayar["arama"] not in ("uniref50", "uniref90", "uniref100", "sorgu"):
        raise ValueError("Arama türü uniref50, uniref90, uniref100 ya da sorgu olmalı.")
    if klasor is None:
        klasor = yeni_klasor(ayar, kimlik)
    istemci = istemci or uniprot.UniProtIstemcisi()
    durum = HatDurumu(klasor)
    durum.veri.update(durum="calisiyor", baslangic=time.time(), sorgu=kimlik)
    durum.kaydet()

    rapor = {
        "tarih": datetime.now().isoformat(timespec="seconds"),
        "sorgu": {"kimlik": kimlik},
        "ayarlar": {k: ayar[k] for k in ("arama", "ozel_sorgu", "sadece_incelenmis", "max_aday",
                                         "min_benzerlik", "max_dizi", "min_uzunluk_orani",
                                         "max_uzunluk_orani", "cpu")},
        "sayilar": {"aday": 0, "secilen": 0},
        "sureler": {},
        "adaylar": [],
    }
    simdiki = None
    try:
        durum.adim("oku", "bitti", kimlik)

        simdiki = "getir"
        durum.adim("getir", "calisiyor")
        t = time.time()
        q = istemci.kayit(kimlik)
        sorgu_dizi = q["dizi"]
        if set(sorgu_dizi) - STANDART_HARFLER:
            raise RuntimeError(f"Sorgu dizisinde BioMatics'in tanımadığı harfler var: "
                               f"{''.join(sorted(set(sorgu_dizi) - STANDART_HARFLER))}")
        rapor["sorgu"].update(ad=q["ad"], protein=q["protein"], organizma=q["organizma"],
                              uzunluk=len(sorgu_dizi), dizi=sorgu_dizi)
        fasta_yaz(os.path.join(klasor, "sorgu.fasta"), [(kimlik, sorgu_dizi)])
        durum.adim("getir", "bitti", f"{q['ad']}, {len(sorgu_dizi)} harf")

        simdiki = "kume"
        durum.adim("kume", "calisiyor")
        sorgu_metni, aciklama, _ = aday_sorgusu(istemci, kimlik, ayar)
        rapor["grup"], rapor["uniprot_sorgusu"] = aciklama, sorgu_metni
        durum.adim("kume", "bitti", aciklama)

        simdiki = "cek"
        durum.adim("cek", "calisiyor")
        adaylar = istemci.ara(sorgu_metni, en_fazla=ayar["max_aday"])
        rapor["sureler"]["uniprot"] = time.time() - t
        rapor["sayilar"]["aday"] = len(adaylar)
        rapor["uniprot_surumu"] = istemci.surum
        durum.adim("cek", "bitti", f"{len(adaylar)} aday")
        if not adaylar:
            raise RuntimeError("UniProt bu grupta hiç protein döndürmedi. 'Sadece incelenmiş' seçeneğini "
                               "kapatmayı ya da daha geniş bir küme (UniRef50) seçmeyi deneyin.")

        simdiki = "benzerlik"
        durum.adim("benzerlik", "calisiyor")
        t = time.time()
        h = hizalayici()
        for a in adaylar:
            a["uzunluk"] = len(a["dizi"])
            a["puan"], a["benzerlik"] = benzerlik(h, sorgu_dizi, a["dizi"]) if a["dizi"] else (0.0, 0.0)
        adaylar.sort(key=lambda a: a["puan"], reverse=True)  # en benzerler en üstte
        rapor["sureler"]["benzerlik"] = time.time() - t
        durum.adim("benzerlik", "bitti", f"{rapor['sureler']['benzerlik']:.1f} sn")

        simdiki = "suz"
        secilenler = suz(adaylar, kimlik, sorgu_dizi, ayar)
        rapor["sayilar"]["secilen"] = len(secilenler)
        rapor["adaylar"] = [{k: a[k] for k in ("kimlik", "ad", "organizma", "incelenmis", "uzunluk",
                                                "benzerlik", "puan", "durum")} for a in adaylar]
        durum.adim("suz", "bitti", f"{len(secilenler)} akraba seçildi")
        if not secilenler:
            raise RuntimeError("Süzgeçten hiç dizi geçmedi. En az benzerliği düşürmeyi ya da uzunluk aralığını genişletmeyi deneyin.")

        simdiki = "yaz"
        girdiler = [(kimlik, sorgu_dizi)] + secilenler  # sorgu en başta
        fasta_yaz(os.path.join(klasor, "input.fasta"), girdiler)
        durum.adim("yaz", "bitti", f"{len(girdiler)} dizi")
        rapor["sayilar"]["istek"] = istemci.istek_sayisi
        rapor_yaz(klasor, rapor)  # BioMatics uzun sürerse ara rapor dursun

        simdiki = "biomatics"
        if ayar["biomatics_calistir"]:
            durum.adim("biomatics", "calisiyor")
            t = time.time()
            hizalama = biomatics_calistir(klasor, ayar)
            rapor["sureler"]["biomatics"] = time.time() - t
            rapor["dogrulama"] = hizalamayi_dogrula(hizalama, girdiler)
            sorguyu_basa_al(hizalama, kimlik)
            durum.adim("biomatics", "bitti", f"{rapor['sureler']['biomatics']:.1f} sn")
        else:
            durum.adim("biomatics", "atlandi", "ayarlarda kapalı")

        simdiki = "rapor"
        rapor_yaz(klasor, rapor)
        durum.adim("rapor", "bitti")
        durum.veri.update(durum="bitti", bitis=time.time())
        durum.kaydet()
        return klasor

    except Exception as e:
        rapor["hata"] = str(e)
        rapor["sayilar"]["istek"] = istemci.istek_sayisi
        rapor_yaz(klasor, rapor)
        if simdiki:
            durum.adim(simdiki, "hata")
        durum.veri.update(durum="hata", hata=str(e), bitis=time.time())
        durum.kaydet()
        raise


def main():
    p = argparse.ArgumentParser(description="Bir proteinin akrabalarını UniProt API'sinden çekip BioMatics ile hizalar.")
    p.add_argument("kimlik", help="UniProt kimliği (örn. P68871) ya da UniProt FASTA dosyası")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--kume", type=int, choices=[50, 90, 100], default=50,
                   help="UniRef benzerlik kümesi (yüzde). Varsayılan 50")
    g.add_argument("--sorgu", help='UniProt sorgusu, örn. "family:globin AND organism_id:9606"')
    p.add_argument("--hepsi", action="store_true", help="İncelenmemiş (TrEMBL) kayıtları da al")
    p.add_argument("--max-aday", type=int, default=VARSAYILAN["max_aday"])
    p.add_argument("--min-benzerlik", type=float, default=VARSAYILAN["min_benzerlik"], help="yüzde")
    p.add_argument("--max-dizi", type=int, default=VARSAYILAN["max_dizi"])
    p.add_argument("--min-oran", type=float, default=VARSAYILAN["min_uzunluk_orani"])
    p.add_argument("--max-oran", type=float, default=VARSAYILAN["max_uzunluk_orani"])
    p.add_argument("--cpu", type=int, default=VARSAYILAN["cpu"])
    p.add_argument("--biomatics", default=VARSAYILAN["biomatics"])
    p.add_argument("--runs-dir", default=VARSAYILAN["runs_dir"])
    p.add_argument("--biomatics-yok", action="store_true", help="Sadece dizileri topla, BioMatics'i çalıştırma")
    a = p.parse_args()

    metin = open(a.kimlik).read() if os.path.isfile(a.kimlik) else a.kimlik
    ayar = {
        "arama": "sorgu" if a.sorgu else f"uniref{a.kume}", "ozel_sorgu": a.sorgu or "",
        "sadece_incelenmis": not a.hepsi, "max_aday": a.max_aday, "min_benzerlik": a.min_benzerlik,
        "max_dizi": a.max_dizi, "min_uzunluk_orani": a.min_oran, "max_uzunluk_orani": a.max_oran,
        "cpu": a.cpu, "biomatics": a.biomatics, "runs_dir": a.runs_dir,
        "biomatics_calistir": not a.biomatics_yok,
    }
    try:
        klasor = hatti_calistir(metin, ayar)
    except Exception as e:
        print(f"HATA: {e}", file=sys.stderr)
        sys.exit(1)
    print(open(os.path.join(klasor, "rapor.txt"), encoding="utf-8").read())
    print(f"Sonuçlar: {klasor}")


if __name__ == "__main__":
    main()
