"""
UniProt REST API ile konuşan küçük istemci.

API adresi: https://rest.uniprot.org  (anahtar gerekmez, herkese açık)
Belgeler  : https://www.uniprot.org/help/api

Kibar kullanım kuralları burada uygulanıyor:
  - Her isteğin arasında kısa bir bekleme var (saniyede en fazla birkaç istek).
  - UniProt "yavaşla" derse (HTTP 429) ya da geçici hata verirse (5xx),
    söylediği kadar (Retry-After) ya da giderek artan sürelerle bekleyip tekrar deniyoruz.
  - Çok sonuçlu aramalarda sonuçlar sayfa sayfa geliyor. Bir sonraki sayfanın adresi
    cevabın "Link" başlığında yazıyor; onu izliyoruz.
"""

import os
import re
import time

import requests

# Test için sahte bir sunucuya yönlendirilebilsin diye ortam değişkeninden okunuyor.
TABAN = os.environ.get("UNIPROT_URL", "https://rest.uniprot.org").rstrip("/")

KIMLIK_DESENI = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-\d+)?$"
)


class UniProtHatasi(RuntimeError):
    pass


class UniProtIstemcisi:
    def __init__(self, bekleme=0.2, deneme=5, zaman_asimi=60):
        self.oturum = requests.Session()
        self.oturum.headers["User-Agent"] = "BioMatics-otomasyon (Turk-Alman Universitesi)"
        self.bekleme = bekleme          # iki istek arası en az bu kadar saniye
        self.deneme = deneme            # hata olursa en fazla kaç kez denenecek
        self.zaman_asimi = zaman_asimi
        self._son_istek = 0.0
        self.surum = None               # UniProt sürümü, örn. "2026_05"
        self.istek_sayisi = 0
        self.sayfa_boyutu = 500         # UniProt'un izin verdiği en büyük sayfa

    def _get(self, url, params=None):
        for i in range(self.deneme):
            fark = time.time() - self._son_istek
            if fark < self.bekleme:
                time.sleep(self.bekleme - fark)
            self._son_istek = time.time()
            self.istek_sayisi += 1
            try:
                cevap = self.oturum.get(url, params=params, timeout=self.zaman_asimi)
            except requests.RequestException as e:
                if i == self.deneme - 1:
                    raise UniProtHatasi("UniProt'a bağlanılamadı. İnternet bağlantısını kontrol edin "
                                        f"({type(e).__name__}).") from e
                time.sleep(2 ** i)
                continue

            if cevap.status_code in (429, 500, 502, 503, 504):
                if i == self.deneme - 1:
                    raise UniProtHatasi(f"UniProt şu an cevap vermiyor (HTTP {cevap.status_code}). Biraz sonra tekrar deneyin.")
                bekle = cevap.headers.get("Retry-After")
                time.sleep(float(bekle) if bekle and bekle.replace(".", "", 1).isdigit() else 2 ** i)
                continue
            if cevap.status_code == 400:
                raise UniProtHatasi(f"UniProt sorguyu anlamadı: {self._hata_mesaji(cevap)}")
            if cevap.status_code == 404:
                raise UniProtHatasi("UniProt'ta böyle bir kayıt yok.")
            if cevap.status_code != 200:
                raise UniProtHatasi(f"UniProt beklenmeyen bir cevap verdi (HTTP {cevap.status_code}).")

            self.surum = cevap.headers.get("X-UniProt-Release", self.surum)
            return cevap
        raise UniProtHatasi("UniProt'a ulaşılamadı.")

    @staticmethod
    def _hata_mesaji(cevap):
        try:
            return "; ".join(cevap.json().get("messages", [])) or cevap.text[:200]
        except ValueError:
            return cevap.text[:200]

    @staticmethod
    def _sonraki_sayfa(cevap):
        # Link: <https://rest.uniprot.org/...&cursor=abc>; rel="next"
        m = re.search(r'<([^>]+)>;\s*rel="next"', cevap.headers.get("Link", ""))
        return m.group(1) if m else None

    # ------------------------------------------------------------ istekler

    def kayit(self, kimlik):
        """Tek bir proteini kimliğiyle getirir: (kimlik, ad, protein adı, organizma, dizi)."""
        satirlar = self.ara(f"accession:{kimlik}", en_fazla=1)
        if not satirlar:
            raise UniProtHatasi(f"{kimlik} UniProt'ta bulunamadı.")
        return satirlar[0]

    def uniref_kumesi(self, kimlik, seviye):
        """Proteinin bulunduğu UniRef kümesinin adını ve üye sayısını döndürür.
        seviye: 50, 90 ya da 100 (yüzde benzerlik)."""
        cevap = self._get(f"{TABAN}/uniref/search", params={
            "query": f"uniprot_id:{kimlik} AND identity:{seviye / 100:g}",
            "fields": "id,name,count", "format": "tsv", "size": 1,
        })
        satirlar = cevap.text.strip().splitlines()[1:]
        if not satirlar:
            raise UniProtHatasi(f"{kimlik} için UniRef{seviye} kümesi bulunamadı.")
        s = satirlar[0].split("\t")
        return s[0], int(s[2]) if len(s) > 2 and s[2].isdigit() else None

    def ara(self, sorgu, en_fazla=500):
        """UniProtKB'de arama yapar, sayfaları izleyerek en fazla 'en_fazla' kayıt getirir.
        Her kayıt bir sözlük: kimlik, ad, protein, organizma, incelenmis, dizi."""
        alanlar = "accession,id,protein_name,organism_name,reviewed,length,sequence"
        url = f"{TABAN}/uniprotkb/search"
        params = {"query": sorgu, "fields": alanlar, "format": "tsv",
                  "size": min(self.sayfa_boyutu, en_fazla)}
        kayitlar = []
        while url and len(kayitlar) < en_fazla:
            cevap = self._get(url, params=params)
            params = None  # sonraki sayfanın adresi zaten bütün parametreleri içeriyor
            satirlar = cevap.text.splitlines()
            if not satirlar:
                break
            basliklar = satirlar[0].split("\t")
            for satir in satirlar[1:]:
                if not satir.strip():
                    continue
                d = dict(zip(basliklar, satir.split("\t")))
                kayitlar.append({
                    "kimlik": d.get("Entry", ""),
                    "ad": d.get("Entry Name", ""),
                    "protein": d.get("Protein names", ""),
                    "organizma": d.get("Organism", ""),
                    "incelenmis": d.get("Reviewed", "").lower() == "reviewed",
                    "dizi": d.get("Sequence", "").upper(),
                })
                if len(kayitlar) >= en_fazla:
                    break
            url = self._sonraki_sayfa(cevap)
        return kayitlar


def kimlik_mi(metin):
    return bool(KIMLIK_DESENI.match(metin.strip().upper()))
