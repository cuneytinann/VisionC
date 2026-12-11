# Veri Manifesti

Veri dosyaları zip'te yok. `bash kod/veri_indir.sh veri` hepsini aşağıdaki sabit sürümlerden indirir,
`.seq` dosyalarını üretir ve sha256'larını doğrular.

## Kaynak dosyalar

| Ad | Kaynak (git deposu @ commit) | Yol | Bayt | sha256 |
|---|---|---|---|---|
| İnsan chr21 (GRCh38) | github.com/nf-core/test-datasets @ `e5a49a97da999f18313b24727683506f89ddce37` (dal: modules) | `data/genomics/homo_sapiens/genome/chr21/sequence/genome.fasta` | 47.488.490 | `634829fe7eba3074f481818a448f7e504e19bdcb992d3388aad4de034739e0b2` |
| Güve mitokondrisi (MW539688.1, *Theretra latreillii lucasii*) | aynı depo ve commit | `data/genomics/eukaryotes/deilephila_porcellus/mito/MW539688.1.fasta` | 15.646 | `727a34894a35651696b7d3592ba7ab382003f762f68d625e24179d2380a04f28` |
| İnsan chr20 (Ensembl GRCh38, gzip) | aynı depo ve commit | `data/genomics/homo_sapiens/riboseq_expression/Homo_sapiens.GRCh38.dna.chromosome.20.fa.gz` | 18.833.053 | `1b8cd336cc563d36595fc4148956fbafceb6441f6d8003ff2a78d7e31765d10c` |
| Fare chr19 (gzip, yumuşak maskeli) | aynı depo ve commit | `data/genomics/mus_musculus/genome/chr19.fa.gz` | 19.143.071 | `aa64f5018981c0cb1463ce1bbc33ed86317d25aa611abde34fe52ed068975ada` |
| E. coli (Canterbury büyük derlemi) | github.com/nabcouwer/large @ `d1473c2cec648fe68d38756ec15900e21861e9c4` (corpus.canterbury.ac.nz kopyası) | `E.coli` | 4.638.690 | `9125dfd87315961ef4286f3856098069e050cc3a2abe65735fe43e69d1996f40` |

## Üretilen ACGT akışları (`kod/prep.py`: başlıklar atılır, büyük harfe çevrilir, ACGT dışı her şey çıkarılır)

| Dosya | Baz | GC | Yan bilgi | sha256 |
|---|---|---|---|---|
| `chr21.seq` | 38.038.571 | %41,07 | 8.671.409 N (36 blok), 3 başka IUPAC harfi, küçük harf yok | `eeab359a0e89ecc09237dbd8f1ededd0dffef331ee844ba1220810c4a3288c9b` |
| `ecoli.seq` | 4.638.690 | %50,79 | tamamı küçük harf (tek maske bloğu), N yok | `f984f7f2235ebda01b53e14cec5dbc663cdbead804cd95d43dd5237a507c1212` |
| `mito.seq` | 15.354 | %19,38 | yok | `efde32a2203338637715309af22822d0eb55fec477f41b5c52310dc49c4f3475` |
| `chr21_5M.seq` | 5.000.000 | — | `chr21.seq`'in 1.000.000. baytından başlayan dilim (geliştirme, hızlı deneme) | `cfd835c1109ba2ef1477e9cfac88307a44fb6f488089134458f22a705d598dc4` |
| `chr20.seq` | 63.944.257 | — | 499.910 N (90 blok), küçük harf yok | `51aff5c5699e5b67ec8c1b42a3eb85ef4b23c28f70b2976832eef73fe7d24061` |
| `chr20_8M.seq` | 8.000.000 | — | `chr20.seq`'in 30.000.000. baytından başlayan dilim — **AYAR SETİ** (parametreler yalnız burada ayarlanır) | `7d7165507282fb651c217cf8fc6e5dbebea74bf10227b57a7ab2488c45f22295` |
| `chr21_1M_rnd.seq` | 1.000.000 | %34,81 | `chr21.seq`'in 10.402.220. baytından başlayan dilim (`random.Random(20261207)` ile seçildi) — formül keşfi örneği | `7afb2d8b8760509dc90a21f9c59a97adb407a6700519010b54428577975f916a` |
| `mm_chr19.seq` | 58.220.004 | — | 3.200.000 N (3 blok), 23.901.839 küçük harf (92.565 maske bloğu) — **DIŞ TEST** (geliştirme sırasında bakılmaz) | `dabee770db71f9577e16b17b18f3aace8feebb995d48ba3f05fc64cf64c674cd` |

## Rolleri

- Geliştirme: `chr21`, `chr21_5M`, `ecoli`, `mito`
- Ayar: `chr20_8M`
- Dış test (sürüm çıkarken bir kez): `mm_chr19`, ileride DNA derlemi, T2T, P. falciparum

Not: fare chr19'daki 92.565 maske bloğu .2bit tarzı (blok başına 8 bayt) 740 KB tutar; yan bilginin akıllıca
kodlanması yumuşak maskeli genomlarda önemli.

## Araçlar

| Araç | Kaynak @ commit | Lisans |
|---|---|---|
| JARVIS3 v3.8 | github.com/cobilab/jarvis3 @ `519b431095a70219bfb4c474628bc7398f666fd0` (2026-03-14; deponun son commit'i, hiç PR yok) | GPLv3 |
| GeCo3 v1.0 | github.com/cobilab/geco3 @ `6d5c4f45ee7fe785de12414f19376519121d78ba` (2023-01-25), `src/` içinde `make` | GPLv3 |
| NAF 1.3 | github.com/KirillKryukov/naf @ `2c8684c17de96f0b4da3b43393c230d3a39d0b67` (2021-11-30), `git clone --recursive` + `make` (zstd alt modülüyle) | zlib/BSD |
| zstd, bzip2, xz | Ubuntu 24.04 paketleri (apt) | BSD / BSD benzeri / kamu malı |

Kıyas betiği yolları: `JARVIS=…/jarvis3/src/JARVIS3`, `GECO=…/geco3/src`, `NAF=…/naf` (ya da `--jarvis/--geco/--naf`).
Bu araçlar 2026-12-09'da hız/Pareto kıyası için kuruldu.

## Erişim notları (ölçüm ortamı, 2026-12-07)

- Erişilebilir: GitHub (git klonlama), PyPI, npm, conda.
- Erişilemedi: sweet.ua.pt (DNA derlemi), NCBI, UCSC, Ensembl FTP, PlasmoDB, Hugging Face.
  Bu kaynaklardan eklenen her dosya için bu manifeste kaynak, sürüm ve sha256 yazılır.

## T2T-CHM13 v2.0 (2026-12-10'da indirildi)

| Dosya | Boy | sha256 | Kaynak |
|---|---|---|---|
| `chm13v2.0.fa.gz` | 981.185.361 bayt | `f274b0ee8bc1bca18d231d0eb80d764650d7f02d1fe07c43819e21168224304d` | `https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz` |
| `chm13v2.0.fa` (açılmış) | 3.156.259.703 bayt | | 25 kayıt (chr1–22, X, Y, M), 80 sütun, küçük/büyük harf karışık (yumuşak maske) |

Ölçüm ortamında tutulur, depoya girmez. Sınıfı: **ölçüm** (ayar yapılmaz).
