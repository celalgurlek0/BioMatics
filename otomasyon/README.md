# BioMatics Otomasyon

Bir proteinin UniProt kimliğini veriyorsun (örneğin `P68871`). Sistem akrabalarını **UniProt API**'sinden çekiyor, sorguya en çok benzeyenleri seçiyor, **BioMatics**'e veriyor ve hizalamayı gösteriyor. Hiçbir veritabanı indirilmiyor; her şey çalışırken UniProt'tan isteniyor.

```
UniProt kimliği → sorgu proteini → akraba grubu (UniRef kümesi ya da özel sorgu) → adayları çek
→ benzerlik hesapla → süz → input.fasta → BioMatics → hizalama + rapor
```

## Kurulum

Linux gerekiyor (Ubuntu, Windows'ta WSL ya da okul sunucusu). İnternet bağlantısı şart.

```bash
sudo apt install -y g++ python3-pip     # yoksa
cd otomasyon
bash kurulum.sh                          # Python paketleri + reponun kökündeki BioMatics'i derler
```

## Kullanım

**Arayüz:**
```bash
python3 app.py                 # tarayıcıda http://127.0.0.1:5000
python3 app.py --host 0.0.0.0  # sunucuda; ağdaki diğer bilgisayarlar sunucu-adresi:5000 ile açar
```

**Komut satırı:**
```bash
python3 pipeline.py P68871                          # UniRef50 kümesi, sadece Swiss-Prot
python3 pipeline.py P68871 --kume 90 --max-dizi 30
python3 pipeline.py P68871 --sorgu "family:globin AND organism_id:9606"
python3 pipeline.py P68871 --hepsi                  # TrEMBL kayıtları da
python3 pipeline.py --help                          # bütün ayarlar
```

Her çalıştırma `runs/<tarih>_<kimlik>/` altında kendi klasörüne yazılır.

| Dosya | Ne |
|---|---|
| `hizalama_sorgu_basta.fasta` | Hizalama, sorgu en üstte |
| `final_msa.fasta`, `final_msa.a3m` | BioMatics'in ham çıktıları |
| `input.fasta` | BioMatics'e verilen diziler (sorgu ilk sırada) |
| `sorgu.fasta` | Sorgu proteini |
| `rapor.txt`, `rapor.json` | UniProt sürümü, kullanılan sorgu, ayarlar, her adayın benzerliği ve neden seçildiği/elendiği, süreler |
| `durum.json` | Arayüzün ilerlemeyi okuduğu dosya |

## Akrabalar nasıl bulunuyor

UniProt'un API'si etiketlere göre arama yapıyor, dizi benzerliği araması yapmıyor. Bu yüzden iki adım var:

1. **Aday grubu UniProt'tan gelir.**
   - **UniRef kümesi (varsayılan):** UniProt proteinleri benzerliğe göre önceden kümelemiş. UniRef50 en az %50, UniRef90 en az %90 benzeyenleri bir araya getiriyor. Sorgunun kümesini bulup üyelerini istiyoruz.
   - **Özel sorgu:** uniprot.org arama kutusuna yazılan her şey (`gene:HBB`, `family:globin`, `organism_id:9606`, `length:[100 TO 200]`...).
2. **En benzerleri biz seçiyoruz.** Her aday sorguyla Biopython'un ikili hizalamasıyla (gerçek BLOSUM62, yerel hizalama) karşılaştırılıyor. Benzerlik = aynı harfin denk geldiği pozisyon sayısı / sorgu uzunluğu.

## Ayarlar

| Ayar | Varsayılan | Neden |
|---|---|---|
| Akraba grubu | UniRef50 | Yakın ve orta uzaklıkta akrabalar. UniRef90 çok benzer diziler verir. |
| Sadece incelenmiş | açık | Swiss-Prot kayıtları uzmanlarca kontrol edilmiş. TrEMBL çok daha büyük ama otomatik. |
| En fazla aday | 500 | UniProt'tan istenen en fazla kayıt; hepsi sorguyla karşılaştırılır. |
| En az benzerlik | %30 | Bunun altı genelde güvenilir akraba sayılmaz. |
| En fazla dizi | 20 | BioMatics yavaş: 20 dizi, 150 harf yaklaşık 40 saniye. |
| Uzunluk aralığı | sorgunun 0,5–2 katı | Çok kısa parçalar ve çok uzun, başka bölgeler içeren proteinler hizalamayı bozar. |

Süzgeç sırası: sorgunun kendisi, aynı dizi daha önce alındı mı, BioMatics'in tanımadığı harf (X, U, B, Z), uzunluk, benzerlik, sınır doldu mu.

## UniProt API'si hakkında

- Adres `https://rest.uniprot.org`. **Anahtar ya da kayıt gerekmiyor.**
- Kesin bir istek sınırı yok ama kamuya açık bir servis. `uniprot.py` kibar davranıyor: istekler arasında kısa bekleme, "yavaşla" (HTTP 429) ya da geçici hata gelirse bekleyip en fazla 5 kez tekrar deneme, çok sonuçlu aramalarda sayfa sayfa okuma.
- Bir çalıştırma genelde 3–5 istek yapıyor (sorgu proteini, küme, adaylar).
- UniProt her 8 haftada bir güncelleniyor. Aynı sorgu farklı zamanlarda farklı sonuç verebilir; bu yüzden rapor UniProt sürüm numarasını kaydediyor.
- **Lisans:** UniProt verisi CC BY 4.0. Kullanılan her yerde (makale, sunum) UniProt'a atıf yapılmalı.

## İnternetsiz deneme

`test/sahte_uniprot.py`, UniProt API'sinin kullandığımız kısmını taklit eden küçük bir sunucu (örnek veri: HMMER öğretici setindeki 45 globin ve karşılaştırma için alakasız proteinler; insan hemoglobin beta gerçek kimliğiyle `P68871`). Sayfalama ve "yavaşla" cevabını da taklit ediyor.

```bash
python3 test/sahte_uniprot.py &                     # http://127.0.0.1:8765
UNIPROT_URL=http://127.0.0.1:8765 python3 app.py
```

## Tasarım kararları

- **Her iş kendi klasöründe.** BioMatics hep `input.fasta`'yı okuyup hep aynı adlarla yazıyor; iki iş aynı klasörde çalışırsa birbirini ezer.
- **İşler tek kuyrukta sırayla.** BioMatics işlemcinin hepsini kullanıyor.
- **Doğrulama.** BioMatics bittikten sonra her satırdan boşluklar silinince girdideki dizinin aynen geri geldiği kontrol edilir.
- **Sorgu en üstte.** BioMatics çıktı sırasını karıştırıyor; `hizalama_sorgu_basta.fasta` sorguyu başa alır.
- **Her şey kayıtlı.** `rapor.json` UniProt sürümünü, gönderilen sorguyu ve bütün ayarları tutar.

## Bilinen sınırlar

- Sorgu olarak UniProt kimliği gerekiyor. UniProt'ta olmayan bir diziyle başlamak için ayrıca bir benzerlik arama servisi gerekir.
- Hizalamanın kalitesi BioMatics'e ait. Bu yazılım doğru dizileri toplayıp BioMatics'e doğru biçimde veriyor.
- Arayüzde kullanıcı girişi yok. Sunucuda herkese açmadan önce düşünülmeli.
