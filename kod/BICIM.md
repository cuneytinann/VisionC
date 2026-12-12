# VisionC dosya biçimi VSC7 (v0.11; 1.0 adayı)

Bütün sayılar küçük-endian. `vu` = işaretsiz LEB128 (7 bit/bayt, düşük bitler önce, en çok 10 bayt).
`zz` = işaretli tamsayının zigzag'li `vu`'su (0, −1, 1, −2 … → 0, 1, 2, 3 …).

## 1. Başlık

| Alan | Tür | Açıklama |
|---|---|---|
| imza | 4 bayt | `VSC7` |
| alt sürüm | u8 | dosyayı açmak için gereken en düşük biçim sürümü: 0, 1, 2 ya da 3 (aşağıda) |
| kip | u8 | 0 = FASTA/DNA ayrıştırma, 1 = ham (genel metin modeli), 2 = sakla (sıkıştırılmamış) |
| boy | vu | özgün dosyanın bayt sayısı (< 2^32 − 16) |
| özet | u64 | özgün dosyanın FNV-1a 64 özeti (başlangıç 0xcbf29ce484222325, çarpan 0x100000001b3) |

**Alt sürüm.** 0: v0.6–v0.8 açıcıları da açar. v0.9 şu durumlarda 0 yazar: kip 1, kip 2, baz içermeyen dosya (n = 0)
ve v0.8 modeliyle (`-E`) sıkıştırılmış DNA; bu dosyalar v0.8'in ürettiğiyle bayt bayt aynıdır. 1: DNA akışı v0.9 modelinin
alanlarını (YER, OZ) kullanır; v0.10'un `-8` çıktısı v0.9'un varsayılan çıktısıyla bayt bayt aynıdır. 2: v0.10'un varsayılan
modeli (`-7`) b2 = 1 ile yazılmıştır. 3: DNA akışı 2 bitlik (seviye 0, bayrak b3; v0.11 ve sonrası açar). Açıcı 0–3'ü kabul
eder, daha büyüğünü reddeder.

b2 = 1'in ("varsayılan model") anlamı alt sürüme bağlıdır: 0'da v0.8'in varsayılanı, 1'de v0.9'un varsayılanı (v0.10'da `-8`),
2'de v0.10'un varsayılanı = v0.9'unki, düzeltici ağ kapalı (NN = 0; v0.10'da `-7`). Varsayılan seviye değiştikçe alt sürüm
artar; eski anlamlar değişmez.

**kip 2:** ardından özgün dosyanın `boy` baytı.
**kip 1:** ardından bütün dosya, metin modeliyle (§4) tek akış olarak, dosya sonuna kadar.
**kip 0:**

| Alan | Tür | Açıklama |
|---|---|---|
| bayrak | u8 | b0 = son satırın satır sonu var; b1 = temel satır sonu CRLF; b2 = model ayarları varsayılan; b3 = 2 bit DNA akışı (yalnız alt sürüm 3, b2 = 0) |
| n | vu | DNA akışındaki baz sayısı (ACGT/acgt) |
| tablolar | 4 × u8 | yalnız n > 0 ve b3 = 0 ise: HBH, K2B, MTB, R1B (tablo bit sayıları) |
| model ayarları | | yalnız n > 0, b2 = 0 ve b3 = 0 ise: ağaç türü (`c`/`z`), ağaç sırası (4 × 2 bit), ir, model bayrakları (b0 tekrar kümeleri, b1 SSE, b2 indel, b3 ağ, b4 değiştirme), K2, K2S, MX, NLIM, NH, RK, S11, PA4, PB4 (u8), RMAX (vu), RG, RBETA, RLIM, IND_T, LWINIT, LR, LR2, NLR (8 × zz) |
| v0.9 alanları | | yalnız n > 0, b2 = 0 ve alt sürüm 1 ise, model ayarlarının ardından: YER (u8), OZ (vu), YR (5 × u8), HAR, HAR2, GCR (u8), HAE[3], HAE2[3], GCE[3] (9 × vu) |
| 4 akış dizini | | sırayla başlıklar, düzen, istisnalar, maske: her biri ham boy (vu); ham boy > 0 ise sıkışık boy (vu) |

**2 bit DNA akışı (b3 = 1, seviye 0).** Model alanları yoktur. Dört akış ham saklanır: sıkışık boy = ham boy ve akışın
baytları olduğu gibi. Akışlardan sonra dosyanın kalanı tam olarak ⌈n/4⌉ bayttır: her bayt 4 baz taşır, ilk baz en üst iki
bitte (A = 0, C = 1, G = 2, T = 3); son bayttaki kullanılmayan bitler 0'dır (açıcı başka değeri bozuk sayar). DNA olmayan
dosyalar seviye 0'da kip 2 ile (olduğu gibi) saklanır.

Seviyeler (`-0..-9`) yalnız bu alanları seçer; seviye numarası dosyaya yazılmaz, açıcının bilmesi gerekmez. `-0` 2 bit
akışıdır; `-1` ve `-2` ayrılmıştır (henüz yok); `-3`…`-9` modeldir (v0.10'un `-1`, `-3`, `-5`, `-6`, `-7`, `-8`, `-9`
ayarları, çıktıları bayt bayt aynı). `-7` ve `-8` dışındaki model seviyeleri b2 = 0 ile tam ayar bloğunu yazar.
Varsayılan model ayarları: `cift:ATCG`, ir 1, bütün bayraklar 1, K2 20, K2S 1, MX 3, NLIM 255, NH 32, RK 12, S11 16,
PA4 6, PB4 2, RMAX 64, RG 58982, RBETA 58982, RLIM 589824, IND_T 65536, LWINIT −435412, LR 67109, LR2 33554, NLR 201327.

**v0.9 modeli (alt sürüm 1).** b2 = 1 iken varsayılan: yukarıdaki ayarlar + YER 2, OZ 511, YR 4,6,4,4,5, HAR 6, HAR2 3,
GCR 5, HAE = HAE2 = 9830, 19660, 26214, GCE = 21627, 27525, 34079 (eşikler Q16). Alt sürüm 0'da YER 1, OZ 0 (v0.8 modeli).

| Alan | Anlamı |
|---|---|
| YER | karma bağlam tablolarında küme yolu: 1 = tek kova, uyuşmazlıkta üzerine yazılır; 2 = komşu iki kova (dizin ve dizin ^ 1), eşleşen yoksa kök sayacı küçük olan atılır (eşitlikte çift dizinli) |
| OZ b0 | yerel bileşim: 2^-YR[k] hızıyla uyarlanan 5 olasılık (0. derece iki hız, 1., 2., 3. derece), karıştırıcıya 5 ek girdi; YR[k] = 0 ise o girdi 0 |
| OZ b1 | 2. karıştırıcının ağırlık kümesi × uzun pencereli hata sınıfı (4) |
| OZ b2 | 1. karıştırıcının ağırlık kümesi × kısa pencereli hata sınıfı (4) |
| OZ b3 | 3. karıştırıcının ağırlık kümesi × yerel GC sınıfı (4) |
| OZ b4 | son katman karıştırıcısının ağırlık kümesi × uzun pencereli hata sınıfı |
| OZ b5 | 2. SSE bağlamı × uzun pencereli hata sınıfı |
| OZ b6 | 1. SSE bağlamı × kısa pencereli hata sınıfı × yerel GC sınıfı |
| OZ b7 | 2. SSE bağlamı × yerel GC sınıfı |
| OZ b8 | 3. SSE: bağlam son 7 baz; son olasılık (p + 2·a1 + 2·a2 + 2·a3) / 7 (kapalıyken (p + 2·a1 + 2·a2) / 5) |

Hata ortalaması: kodlanan her bitte e ← e + ((|y·65536 − p| − e) >> HAR) (uzun) ve HAR2 (kısa), başlangıç 26214; sınıf =
eşiklerden (HAE, HAE2) küçük kaldığı ilk aralık. GC ortalaması: her bazda g ← g + ((C/G ise 65535, değilse 0) − g) >> GCR,
başlangıç 26870; sınıf GCE'ye göre. Sınıflar bazın başında hesaplanır ve o bazın bütün bitlerinde kullanılır. Bütün
kaydırmalar aritmetiktir. Tam tanım: `visionc.c`, `run` ve `kova_al`.

Başlıktan sonra boş olmayan akışların sıkışık verisi sırayla, ardından DNA akışı dosya sonuna kadar.
Açıcı başlıktaki her alanı sınır denetiminden geçirir; tutarsız dosya "bozuk" (çıkış 1) sayılır.

## 2. Satırlar (kip 0)

Dosya `\n` ile satırlara bölünür; `\n`'den hemen önceki `\r` satır sonuna aittir (başka yerdeki `\r` içeriktir).
Dosya `\n` ile bitmiyorsa son satırın satır sonu yoktur (bayrak b0 = 0). `>` ile başlayan satır **metin satırıdır**;
diğerleri (boş satırlar dahil) **dizi satırıdır**. Dizi satırlarının baytlarına **kalıntı** denir.

## 3. Akışlar (ham biçimleri; her biri §4 metin modeliyle ayrı sıkıştırılır)

- **başlıklar:** her metin satırının `>`'dan sonraki içeriği + `\n`, dosyadaki sırayla.
- **düzen:** `vu T` (metin satırı sayısı); ardından T + 1 blok (ilk metin satırından önceki dizi satırları, sonra her metin
  satırından sonrakiler). Her blok: `vu koşu sayısı`, her koşu `vu satır uzunluğu, vu (tekrar − 1)`: satır uzunluklarının
  koşu uzunluğu kodlaması. Ardından `vu sapma sayısı` ve sapmaların satır sıra numaraları (artan, ilk değer 0'dan, sonra
  farklar). Sapma: satır sonu türü (LF/CRLF) bayrak b1'den farklı olan satır. Satır sırası metin + dizi satırlarını sayar.
- **istisnalar:** ACGT/acgt olmayan kalıntı baytlarının koşuları: `vu boşluk` (önceki koşunun sonundan bu yana kalıntı
  sayısı), `u8 bayt`, `vu (uzunluk − 1)`. Konumlar bütün kalıntılar üzerinde sayılır.
- **maske:** DNA bazlarının (yalnız ACGT/acgt) büyük/küçük harf koşuları, büyük harfle başlayarak sırayla
  (ilk koşu 0 olabilir). Son koşu yazılmaz (dizinin sonuna kadar sürer); akış boşsa her şey büyük harf.
- **DNA:** n baz, 2 bitlik kodlar A=0 C=1 G=2 T=3, VisionC DNA modeliyle (`visionc.c`, `run`) kodlanır.

Geri kurma: bloklar ve metin satırları sırayla yazılır; her dizi satırı için düzen uzunluğu kadar kalıntı: kalıntı bir
istisna koşusundaysa o bayt, değilse sıradaki baz (maskeye göre büyük ya da küçük). Satır sonu: son satırda b0 = 0 ise
yok; değilse b1 ve sapma listesine göre `\n` ya da `\r\n`. Açıcı bütün akışların tam tüketildiğini, sayıların tuttuğunu
ve sonunda özetin aynı olduğunu denetler; tutmazsa çıktı yazılmaz (çıkış 2). Çıktı önce `<hedef>.vctmp`'ye yazılır,
başarıda adı değiştirilir.

## 4. Metin modeli

Bayt düzeyinde, bit bit (en anlamlı bit önce) bağlam karıştırma; bütün hesaplar tamsayı:
0, 1, 2, 3, 4, 6 baytlık bağlamlar (karma tablolar, 2^bit giriş; bit = log2(2 × ham boy), 10..22 arası), sayaç sınırı 30,
karıştırıcı ağırlıkları bayttaki bit önekiyle (256) seçilir, öğrenme hızı 0,015; SSE (256 × 33), son olasılık
(p + 3·SSE) / 4. Aritmetik kodlayıcı DNA akışıyla aynı (32 bit; bitişte en çok 1 bayt; açıcı eksik baytları 0 okur).

## 5. Denetim

- `kod/test/tasinabilirlik.sh`: 12 derleme/mimari varyantı × 72 dosya (12 girdi × varsayılan, `-E -8` ve `-0`; 12 ayar kümesi × 3 girdi; biri `-M` bütçesi),
  bayt bayt aynı olmalı; `-E -8` çıktıları arşivdeki v0.8 kaynağının (`kod/visionc_v08.c`), `-8` çıktıları arşivdeki v0.9
  kaynağının (`kod/visionc_v09.c`) varsayılan çıktılarıyla bayt bayt aynı olmalı.
- `kod/test/bulanik.py`: rastgele FASTA/ikili dosyaların gidiş-dönüşü ve bozulmuş .vc dosyaları (temizleyicili derleme).
