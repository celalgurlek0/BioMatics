"""
BioMatics otomasyonu için web arayüzü. Veriler UniProt API'sinden çekilir.

Çalıştırma:
  python3 app.py                 -> http://127.0.0.1:5000
  python3 app.py --host 0.0.0.0  -> sunucuda, ağdaki diğer bilgisayarlar da açabilsin diye

İşler tek bir kuyrukta sırayla çalışır. BioMatics işlemciyi tamamen kullandığı için
iki işi aynı anda çalıştırmak ikisini de yavaşlatır.
"""

import argparse
import json
import os
import queue
import re
import threading
import time
import traceback

from flask import Flask, abort, jsonify, redirect, render_template, request, send_from_directory, url_for
from Bio import SeqIO

import pipeline
import uniprot

app = Flask(__name__)
AYAR = dict(pipeline.VARSAYILAN)

is_kuyrugu = queue.Queue()


def isci():
    while True:
        klasor, metin, ayar = is_kuyrugu.get()
        try:
            pipeline.hatti_calistir(metin, ayar, klasor)
        except Exception:
            traceback.print_exc()  # hata zaten durum.json'a yazıldı
        finally:
            is_kuyrugu.task_done()


def klasor_yolu(is_id):
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", is_id):
        abort(404)
    yol = os.path.join(AYAR["runs_dir"], is_id)
    if not os.path.isdir(yol):
        abort(404)
    return yol


def json_oku(yol):
    try:
        with open(yol, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, json.JSONDecodeError):
        return None


def gecmis_isler(limit=15):
    isler = []
    if not os.path.isdir(AYAR["runs_dir"]):
        return isler
    for ad in sorted(os.listdir(AYAR["runs_dir"]), reverse=True)[:limit]:
        d = json_oku(os.path.join(AYAR["runs_dir"], ad, "durum.json")) or {}
        r = json_oku(os.path.join(AYAR["runs_dir"], ad, "rapor.json")) or {}
        isler.append({
            "id": ad,
            "sorgu": d.get("sorgu") or r.get("sorgu", {}).get("ad", "?"),
            "durum": d.get("durum", "?"),
            "secilen": r.get("sayilar", {}).get("secilen"),
            "tarih": ad[:17].replace("_", " "),
        })
    return isler


def sayfa(hata=None, form=None, kod=200):
    return render_template("index.html", ayar=AYAR, isler=gecmis_isler(), hata=hata, form=form or {},
                           uniprot_adresi=uniprot.TABAN), kod


@app.route("/")
def ana_sayfa():
    return sayfa()


@app.route("/baslat", methods=["POST"])
def baslat():
    f = request.form
    try:
        kimlik = pipeline.kimligi_oku(f.get("kimlik", ""))
    except ValueError as e:
        return sayfa(str(e), f, 400)

    arama = f.get("arama", "uniref50")
    if arama not in ("uniref50", "uniref90", "uniref100", "sorgu"):
        return sayfa("Geçersiz arama türü.", f, 400)
    if arama == "sorgu" and not f.get("ozel_sorgu", "").strip():
        return sayfa("Özel UniProt sorgusu seçildi ama sorgu boş.", f, 400)
    try:
        ayar = {
            **AYAR,
            "arama": arama,
            "ozel_sorgu": f.get("ozel_sorgu", "").strip(),
            "sadece_incelenmis": f.get("incelenmis") == "on",
            "max_aday": max(1, min(2000, int(f.get("max_aday", AYAR["max_aday"])))),
            "min_benzerlik": max(0.0, min(100.0, float(f.get("min_benzerlik", AYAR["min_benzerlik"])))),
            "max_dizi": max(1, min(500, int(f.get("max_dizi", AYAR["max_dizi"])))),
            "min_uzunluk_orani": float(f.get("min_oran", AYAR["min_uzunluk_orani"])),
            "max_uzunluk_orani": float(f.get("max_oran", AYAR["max_uzunluk_orani"])),
            "biomatics_calistir": f.get("biomatics") == "on",
        }
    except ValueError:
        return sayfa("Ayarlardan biri sayı değil.", f, 400)

    klasor = pipeline.yeni_klasor(ayar, kimlik)
    with open(os.path.join(klasor, "durum.json"), "w", encoding="utf-8") as fd:
        json.dump({"durum": "sirada", "sorgu": kimlik, "adimlar": [], "kuyruk": is_kuyrugu.qsize()}, fd)
    is_kuyrugu.put((klasor, kimlik, ayar))
    return redirect(url_for("is_sayfasi", is_id=os.path.basename(klasor)))


@app.route("/is/<is_id>")
def is_sayfasi(is_id):
    klasor_yolu(is_id)
    return render_template("is.html", is_id=is_id)


@app.route("/api/is/<is_id>")
def is_durumu(is_id):
    klasor = klasor_yolu(is_id)
    durum = json_oku(os.path.join(klasor, "durum.json")) or {"durum": "bilinmiyor", "adimlar": []}
    rapor = json_oku(os.path.join(klasor, "rapor.json"))
    cevap = {"durum": durum, "rapor": rapor, "simdi": time.time()}
    hizalama = os.path.join(klasor, "hizalama_sorgu_basta.fasta")
    if durum.get("durum") == "bitti" and os.path.isfile(hizalama):
        cevap["hizalama"] = [{"ad": r.id, "dizi": str(r.seq)} for r in SeqIO.parse(hizalama, "fasta")]
    cevap["dosyalar"] = [f for f in INDIRILEBILIR if os.path.isfile(os.path.join(klasor, f))]
    return jsonify(cevap)


INDIRILEBILIR = ["hizalama_sorgu_basta.fasta", "final_msa.fasta", "final_msa.a3m", "input.fasta",
                 "sorgu.fasta", "rapor.txt", "rapor.json", "biomatics_konsol.txt", "msa_debug.log"]


@app.route("/dosya/<is_id>/<ad>")
def dosya(is_id, ad):
    if ad not in INDIRILEBILIR:
        abort(404)
    return send_from_directory(klasor_yolu(is_id), ad, as_attachment=request.args.get("indir") == "1",
                               mimetype="text/plain")


def main():
    p = argparse.ArgumentParser(description="BioMatics otomasyon arayüzü")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=5000)
    p.add_argument("--biomatics", default=AYAR["biomatics"])
    p.add_argument("--runs-dir", default=AYAR["runs_dir"])
    p.add_argument("--cpu", type=int, default=AYAR["cpu"])
    a = p.parse_args()
    AYAR.update(biomatics=os.path.abspath(a.biomatics),
                runs_dir=os.path.abspath(a.runs_dir), cpu=a.cpu)
    threading.Thread(target=isci, daemon=True).start()
    print(f"Arayüz: http://{a.host}:{a.port}")
    app.run(host=a.host, port=a.port, debug=False, threaded=True)


if __name__ == "__main__":
    main()
