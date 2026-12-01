"""
İnternet olmadan denemek için UniProt REST API'sini taklit eden küçük sunucu.

Gerçek API'nin kullandığımız kısımlarını aynı biçimde cevaplar:
  /uniprotkb/search  (TSV, sayfalama için "Link" başlığı, X-UniProt-Release başlığı)
  /uniref/search     (küme adı ve üye sayısı)
İlk istekte bir kez "yavaşla" (HTTP 429) cevabı verir; yeniden deneme mantığını test etmek için.

Veri: test/ornek_veri.fasta (HMMER'in örnek globinleri + alakasız proteinler).
İnsan hemoglobin beta gerçek kimliği ve dizisiyle (P68871) eklendi; diğerlerine sahte kimlik verilir.

Kullanım:
  python3 test/sahte_uniprot.py               # http://127.0.0.1:8765
  UNIPROT_URL=http://127.0.0.1:8765 python3 app.py
"""
import os
import re
import sys
import urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

BURADA = os.path.dirname(os.path.abspath(__file__))
SURUM = "2026_SAHTE"


def yukle():
    kayitlar, ad, dizi = [], None, []
    for satir in open(os.path.join(BURADA, "ornek_veri.fasta")):
        satir = satir.strip()
        if satir.startswith(">"):
            if ad:
                kayitlar.append((ad, "".join(dizi)))
            ad, dizi = satir[1:], []
        elif satir:
            dizi.append(satir)
    if ad:
        kayitlar.append((ad, "".join(dizi)))
    sonuc = []
    for i, (baslik, d) in enumerate(kayitlar):
        isim, aile = (baslik.split() + ["?"])[:2]
        kimlik = f"Q{i:05d}"
        sonuc.append({"kimlik": kimlik, "ad": isim if aile == "globin" else f"{aile.upper()}{i}_TEST",
                      "aile": aile, "dizi": d, "incelenmis": i % 7 != 3})
    # İnsan hemoglobin beta, gerçek UniProt kimliği ve dizisiyle (P68871, 147 harf)
    hbb = ("MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGT"
           "FATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH")
    sonuc.insert(0, {"kimlik": "P68871", "ad": "HBB_HUMAN", "aile": "globin", "dizi": hbb, "incelenmis": True})
    # Süzgeçleri denemek için iki özel kayıt
    sonuc.append({"kimlik": "Q90001", "ad": "HBX_TEST", "aile": "globin", "incelenmis": True,
                  "dizi": hbb[:60] + "X" + hbb[61:]})
    sonuc.append({"kimlik": "Q90002", "ad": "HBL_TEST", "aile": "globin", "incelenmis": True,
                  "dizi": hbb * 3})
    return sonuc


KAYITLAR = yukle()
ILK_ISTEK = {"yapildi": False}


def suz(sorgu):
    sorgu = sorgu.replace("(", " ").replace(")", " ")
    secilen = KAYITLAR
    m = re.search(r"accession:(\S+)", sorgu)
    if m:
        secilen = [k for k in secilen if k["kimlik"] == m.group(1).upper()]
    if "uniref_cluster_" in sorgu or "family:glob" in sorgu:
        secilen = [k for k in secilen if k["aile"] == "globin"]
    m = re.search(r"family:(\w+)", sorgu)
    if m and "glob" not in m.group(1):
        secilen = [k for k in secilen if m.group(1).lower() in k["aile"].lower()]
    if "reviewed:true" in sorgu:
        secilen = [k for k in secilen if k["incelenmis"]]
    return secilen


class Isleyici(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def gonder(self, kod, govde, basliklar=None):
        self.send_response(kod)
        self.send_header("Content-Type", "text/plain; charset=utf-8")
        self.send_header("X-UniProt-Release", SURUM)
        for k, v in (basliklar or {}).items():
            self.send_header(k, v)
        veri = govde.encode()
        self.send_header("Content-Length", str(len(veri)))
        self.end_headers()
        self.wfile.write(veri)

    def do_GET(self):
        if not ILK_ISTEK["yapildi"]:
            ILK_ISTEK["yapildi"] = True
            return self.gonder(429, "Too many requests", {"Retry-After": "1"})
        u = urllib.parse.urlparse(self.path)
        p = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        sorgu = p.get("query", "")
        if u.path == "/uniref/search":
            m = re.search(r"uniprot_id:(\S+)", sorgu)
            kimlik = m.group(1) if m else ""
            if not any(k["kimlik"] == kimlik for k in KAYITLAR):
                return self.gonder(200, "Cluster ID\tCluster Name\tSize\n")
            seviye = {"0.5": 50, "0.9": 90, "1": 100}.get(re.search(r"identity:(\S+)", sorgu).group(1), 50)
            boyut = sum(k["aile"] == "globin" for k in KAYITLAR)
            return self.gonder(200, f"Cluster ID\tCluster Name\tSize\nUniRef{seviye}_{kimlik}\tCluster: test\t{boyut}\n")
        if u.path == "/uniprotkb/search":
            if sorgu.count("(") != sorgu.count(")"):
                return self.gonder(400, '{"messages":["query parse error"]}')
            secilen = suz(sorgu)
            boyut = int(p.get("size", 25))
            bas = int(p.get("cursor", 0))
            sayfa = secilen[bas:bas + boyut]
            satirlar = ["Entry\tEntry Name\tProtein names\tOrganism\tReviewed\tLength\tSequence"]
            for k in sayfa:
                satirlar.append(f"{k['kimlik']}\t{k['ad']}\t{k['aile']} protein\tTest organizma\t"
                                f"{'reviewed' if k['incelenmis'] else 'unreviewed'}\t{len(k['dizi'])}\t{k['dizi']}")
            basliklar = {"X-Total-Results": str(len(secilen))}
            if bas + boyut < len(secilen):
                q = dict(p, cursor=str(bas + boyut))
                basliklar["Link"] = f'<http://{self.headers["Host"]}{u.path}?{urllib.parse.urlencode(q)}>; rel="next"'
            return self.gonder(200, "\n".join(satirlar) + "\n", basliklar)
        self.gonder(404, "not found")


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8765
    print(f"Sahte UniProt: http://127.0.0.1:{port}  ({len(KAYITLAR)} kayıt)")
    ThreadingHTTPServer(("127.0.0.1", port), Isleyici).serve_forever()
