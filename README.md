# VisionC

Kayıpsız DNA sıkıştırıcı. Tek C dosyası, bağımlılık yok, kayan nokta yok.

- FASTA dosyalarını (çok kayıtlı, küçük harf maskeli, N/IUPAC harfli, CRLF satır sonlu) ve düz dizileri **bayt bayt**
  geri getirecek şekilde sıkıştırır. DNA olmayan dosyaları (protein, metin, ikili) genel bir metin modeliyle sıkıştırır.
- Çekirdek tamamen tamsayıdır: aynı girdi her derleyicide (gcc, clang, -O0…-O3, -ffast-math) ve her işlemcide
  (x86-64, ARM64, büyük-endian s390x, 32 bit x86 ve ARM) **aynı dosyayı** üretir. Bir makinede sıkıştırılan dosya
  başka bir makinede açılır.
- Seviye yelpazesi `-0` (desen aramadan 2 bit, disk hızında) ile `-9` (en yüksek oran) arasında; varsayılan `-7`.
- Sürüm: **0.11.1**.

## Sonuçlar

İnsan kromozomu 21 (38 M baz), JARVIS3 (DNA sıkıştırmada güncel en iyi araçlardan biri) ile aynı makinede, aynı gün:

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Bellek |
|---|---|---|---|---|
| VisionC -0 (2 bit, desen aramaz) | 9.509.679 | 2,0000 | 0,2 s | 39 MB |
| VisionC -3 | 7.748.216 | 1,6295 | 19 s | 158 MB |
| VisionC -4 | 7.421.875 | 1,5609 | 41 s | 173 MB |
| JARVIS3 -l 26 | 7.425.925 | 1,5618 | 47 s | 3.960 MB |
| VisionC -6 | 7.216.244 | 1,5177 | 145 s | 648 MB |
| JARVIS3 -l 33 | 7.228.868 | 1,5203 | 168 s | 1.294 MB |
| **VisionC -7 (varsayılan)** | **7.203.204** | **1,5149** | **239 s** | **776 MB** |
| VisionC -9 | 7.193.738 | 1,5129 | 488 s | 2.232 MB |
| JARVIS3 -l 36 (en iyi seviyesi) | 7.208.796 | 1,5161 | 466 s | 5.338 MB |
| JARVIS3 -l 16 | 7.776.574 | 1,6355 | 10,6 s | 206 MB |

Aynı veride öteki araçlar (bit/baz, başka gün ölçüldü): GeCo3 -l 8 1,5806; NAF --level 22 1,7755; zstd -19 1,7752;
xz -9 1,7757.

VisionC'nin -4, -6 ve -7 seviyeleri sırasıyla JARVIS3 -l 26, -l 33 ve -l 36'yı oranda, sürede ve bellekte birlikte
geçiyor. JARVIS3'ün öne geçtiği tek yer hızlı uç: -l 16 10,6 s'de bitiyor; VisionC'nin desen arayan en hızlı seviyesi (-3)
%0,4 küçük ama 19 s. `-0` desen aramadan, saniyenin altında 2 bite iniyor (-l 16'dan %22 büyük). Açma süresi sıkıştırmayla
aynıdır. Seviye 1 ve 2 (bu iki uç arasındaki yeni yöntemler) henüz yok.

Öteki geliştirme verileri (varsayılan seviye; JARVIS3 sütunu ölçtüğümüz en iyi seviyesi):

| Veri | VisionC bit/baz | JARVIS3 bit/baz |
|---|---|---|
| İnsan chr20, 8 M baz | 1,5224 | 1,5295 |
| İnsan chr21, 5 M baz | 1,2072 | 1,2144 |
| İnsan chr21, 1 M baz | 1,7215 | 1,7273 |
| E. coli (4,6 M baz) | 1,8635 | 1,8717 |
| Güve mitokondrisi (15 KB) | 1,6741 | 1,7085 |

**Dış test (fare chr19, 58 M baz).** Geliştirme boyunca hiç kullanılmadı, bu sürümde bir kez ölçüldü:

| Araç ve seviye | Bayt | bit/baz | Sıkıştırma | Açma | Bellek | Geri açma |
|---|---|---|---|---|---|---|
| VisionC -0 (2 bit) | 14.555.037 | 2,0000 | 0,2 s | 0,3 s | 58 MB | OK |
| VisionC -3 | 12.331.686 | 1,6945 | 67 s | 70 s | 183 MB | OK |
| JARVIS3 -l 16 | 12.530.076 | 1,7218 | 40 s | — | 210 MB | — |
| **VisionC -7 (varsayılan)** | 11.734.030 | 1,6124 | 508 s | 454 s | 801 MB | OK |
| VisionC -9 | 11.719.722 | 1,6104 | 863 s | 854 s | 2.257 MB | OK |
| JARVIS3 -l 36 (en iyi seviyesi) | 11.745.341 | 1,6139 | 749 s | — | 5.417 MB | — |

Aynı kromozomun FASTA dosyası (62.648.412 bayt; 3,2 M N, bazların %39'u küçük harf maskeli) VisionC -7 ile 11.955.739 bayta iniyor ve bayt bayt geri açılıyor (OK). VisionC süreleri 2 çekirdekli bir makinede yanında başka bir koşu varken ölçüldü (yaklaşık); JARVIS3 -l 36 tek başına koşturuldu (yanında koşu varken bellek sınırına takılıyordu).

Varsayılan seviye, hiç görmediği bu veride de JARVIS3'ün en iyi seviyesinden küçük çıktı veriyor (%0,10), belleğin
yaklaşık yedide biriyle. Fark kromozom 21'dekinden küçük; hızlı uçta (-3 ile -l 16) VisionC %1,6 küçük.

**Bütün insan genomu (T2T-CHM13 v2.0, 3,16 GB FASTA).** VisionC -3 dosyanın tamamını 27 dakikada 617.785.699 bayta
(1,585 bit/baz) sıkıştırdı ve bayt bayt geri açtı; NAF'ın en yüksek seviyesinden (--level 22) %6,3 küçük ve 1,7 kat
hızlı. `-0` aynı dosyayı 11 saniyede 804.464.920 bayta (2,065 bit/baz: 779 MB baz + 25 MB ham saklanan maske, N
bölgeleri ve başlıklar) paketliyor, 13 saniyede bayt bayt geri açıyor. JARVIS3'ün bütün genom sonucuyla (1,384 bit/baz, 13,7 GB, 641 dk) aynı bellek bütçesinde karşılaştırma henüz
yapılmadı (`kit_t2t/`). İlk tahminimiz bütün genomda JARVIS3'ün gerisinde kaldığımız yönünde; kromozom ölçeğindeki
üstünlük bütün genoma bugünkü modelle taşınmıyor.

Ham ölçümler: `sonuclar/` (`kiyas.csv`, `pareto.html`, `dis_test_mm_chr19.txt`, `t2t_ilk_olcum.txt`, `seviye0_olcum.txt`).

## Derleme

```
gcc -O3 -march=native -o visionc kod/visionc.c
```

clang da olur. `-march=native` yalnız hız içindir; çıktı dosyası derleme seçeneklerinden etkilenmez. Linux x86-64'te,
ayrıca ARM64, büyük-endian s390x ve 32 bit x86/ARM için çapraz derlenip öykünücüde sınandı. Windows'ta WSL ile çalışır;
Windows'un kendi derleyicileriyle ve macOS'ta sınanmadı.

## Kullanım

```
visionc c [seçenekler] girdi cikti.vc     sıkıştır
visionc d cikti.vc geri                   aç (özet tutmazsa hata verir ve dosya yazmaz)
```

| Seçenek | Anlamı |
|---|---|
| `-0` … `-9` | Hız/oran seviyesi, varsayılan `-7`. `-0` desen aramadan 2 bit/baz, disk hızında (N, maske, başlıklar korunur); `-1` ve `-2` ayrılmış (henüz yok); `-3` desen arayan en hızlı (~12 kat) ve ~120–160 MB; `-4` ~6 kat hızlı, oran ~%3 kötü; `-5` ~2,5 kat hızlı, oran ~%0,7 kötü; `-8` sinir ağı açık (~%25 yavaş); `-9` en yüksek oran (yavaş; büyük dosyada ~2,3 GB). |
| `-M bütçe` | Bellek bütçesi (`13.7G`, `14000M` ya da bayt). Tablo boyları bütçeye sığacak en büyük değerlere çıkarılır; bütçe dizinin kendisini ve bütün tabloları kapsar. |
| `-E` | v0.8 modeli: çıktı VisionC 0.6–0.8 ile de açılır, oran biraz düşük. |
| `-q` | Sessiz: yalnız tek satır sonuç (`SONUC ...`). |
| `-H` / `-K` / `-T` | Bağlam tabloları / k=20 dizini / eşleşme tablosu bit sayısı (varsayılan: dizi boyuna göre, en çok 22). |

Sınırlar: girdi en fazla ~4,29 GB. Dizinin tamamı bellekte tutulur: baz başına ~1,25 bayt + tablolar (`-0`'da yalnız
~1 bayt/baz, tablo yok).

## Nasıl çalışır

Bit düzeyinde bağlam karıştırma (context mixing). Her baz iki ikili karara bölünür; her karar için olasılık şu
kaynaklardan gelir:

- 1'den 24'e 12 bağlam derecesi (karma tablolarda sayaçlar),
- uzun tekrarları izleyen işaretçi kümeleri: ileri ve ters tümleyen yönde, k=12 ve k=20 tohum dizinleriyle bulunur,
  küçük ekleme/silmelerde yeniden hizalanır,
- hızlı uyarlanan yerel bileşim modelleri.

Bu tahminler üç karıştırıcıda birleşir. Karıştırıcılar ağırlık kümesini "rejime" göre seçer: modelin yakın geçmişteki
hata düzeyi, yerel GC oranı, eşleşme durumu. Sonra üç aşamalı bir olasılık düzeltmesinden (SSE) geçer ve 32 bit
aritmetik kodlayıcıyla yazılır. -8 ve -9'da ayrıca küçük bir sinir ağı düzeltici olarak çalışır.

Bütün hesaplar sabit noktalıdır; log2, 2^x, bölme ve sıkıştırma eğrileri tamsayı algoritmalarıyla kurulmuş
tablolardır. Bu yüzden sonuç her yerde aynıdır.

Dosya biçiminin ve modelin tam tanımı: `kod/BICIM.md` ve `kod/visionc.c`.

## Doğrulama

- **Taşınabilirlik matrisi** (`kod/test/tasinabilirlik.sh`): 12 derleme/mimari varyantı × 72 dosya; sıkıştırılmış
  dosyalar bayt bayt aynı ve hepsi doğru açılıyor. Son sonuç: `sonuclar/tasinabilirlik_v0111.txt` (0.11.1); önceki
  sürümler: `tasinabilirlik_v011.txt`, `tasinabilirlik_v10.txt`, `tasinabilirlik_v101.txt`.
- **Bozuk ve rastgele girdi testi** (`kod/test/bulanik.py`): UBSan + ASan derlemesiyle rastgele FASTA/ikili dosyalar,
  rastgele seçenekler ve bozulmuş .vc dosyaları; hata 0.
- **Sürüm uyumu:** `-E -8` çıktısı VisionC 0.8'in, `-8` çıktısı 0.9'un varsayılan çıktısıyla bayt bayt aynı; eski
  sürümler bu dosyaları açıyor. Seviyeler 0.11'de yeniden numaralandı: `-3`…`-9`, 0.10'un `-1`, `-3`, `-5`, `-6`, `-7`,
  `-8`, `-9` seviyeleriyle bayt bayt aynı çıktıyı verir. `-0` dosyalarını 0.11 ve sonrası açar.

## Depo düzeni

| Yol | İçerik |
|---|---|
| `kod/visionc.c` | Programın tamamı |
| `kod/BICIM.md` | Dosya biçimi (VSC7) |
| `kod/test/` | Taşınabilirlik matrisi, bozuk girdi testi, test girdisi üreteci |
| `kod/kiyas.py`, `kod/pareto.py`, `kod/jarvis3_kur.sh` | Rakiplerle karşılaştırma, Pareto sayfası, JARVIS3'ü sabit sürümüyle kurma |
| `kod/visionc_v08.c`, `kod/visionc_v09.c` | Önceki sürümler (uyumluluk testi bunlarla karşılaştırır) |
| `kod/veri_indir.sh`, `kod/prep.py` | Geliştirme verilerini sabit sürümleriyle indirip hazırlar |
| `kit_t2t/` | Bütün insan genomunda JARVIS3 ile aynı bellek bütçesinde karşılaştırma kiti (Windows + WSL2) |
| `sonuclar/` | Ham ölçümler (`kiyas.csv`), Pareto sayfası, dış test, T2T ölçümü, taşınabilirlik matrisi |
| `veri/MANIFEST.md` | Veri setlerinin kaynakları ve özetleri (veriler depoda yok) |

## Lisans

MIT. Bkz. `LICENSE`.
