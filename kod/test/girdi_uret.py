"""Taşınabilirlik testi girdileri (kod/test/tasinabilirlik.sh için). Tohumlu, her çalıştırmada aynı dosyalar.
Kullanım: python3 girdi_uret.py CIKTI_KLASORU VERI_KLASORU
VERI_KLASORU'nda chr21_1M_rnd.seq ve mito.seq olmalı (kod/veri_indir.sh indirir).
"""
import os
import random
import sys

d, veri = sys.argv[1], sys.argv[2]
os.makedirs(d, exist_ok=True)
random.seed(20261209)
B = 'ACGT'
TAM = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def rc(s):
    return ''.join(TAM[c] for c in reversed(s))


def mut(s, r):                      # yer değiştirme %80, silme %10, ekleme %10
    o = []
    for c in s:
        x = random.random()
        if x < r * 0.8:
            o.append(random.choice(B))
        elif x < r * 0.9:
            pass
        elif x < r:
            o.append(c)
            o.append(random.choice(B))
        else:
            o.append(c)
    return ''.join(o)


def yaz(ad, s):
    with open(os.path.join(d, ad), 'w') as f:
        f.write(s)


yaz('t0_bos.seq', '')
yaz('t1_tek.seq', 'G')
yaz('t2_21baz.seq', 'ACGTTGCAACGTAGCTAGCTA')
yaz('t3_hepsiA.seq', 'A' * 100000)
yaz('t4_rastgele.seq', ''.join(random.choice(B) for _ in range(100000)))
# tekrar zengini: aileler, mutasyonlu kopyalar, ters tamamlayıcılar, ardışık tekrarlar
aile = [''.join(random.choice(B) for _ in range(random.randint(80, 400))) for _ in range(12)]
s = []
while sum(map(len, s)) < 300000:
    r = random.random()
    if r < 0.35:
        s.append(''.join(random.choice(B) for _ in range(random.randint(10, 300))))
    elif r < 0.7:
        f = mut(random.choice(aile), random.choice([0.0, 0.01, 0.05, 0.15]))
        s.append(rc(f) if random.random() < 0.4 else f)
    elif r < 0.85:
        u = ''.join(random.choice(B) for _ in range(random.randint(1, 12)))
        s.append(mut(u * random.randint(3, 60), 0.03))
    elif len(s) > 5:
        k = ''.join(s[-5:])[:2000]
        s.append(mut(rc(k) if random.random() < 0.5 else k, 0.02))
yaz('t5_tekrar.seq', ''.join(s))
with open(os.path.join(veri, 'chr21_1M_rnd.seq')) as f:
    yaz('t6_chr21_200k.seq', f.read()[300000:500000])
with open(os.path.join(veri, 'mito.seq')) as f:
    yaz('t7_mito.seq', f.read())
# gerçekçi FASTA: 3 kayıt, 60/80 sütun, küçük harf blokları, N blokları, IUPAC, kayıtlar arası boş satır,
# bir kayıt CRLF, son satır sonu yok
with open(os.path.join(veri, 'chr21_1M_rnd.seq')) as f:
    kaynak = f.read()[600000:780000]
parcalar = []
for k, (bas, gen, crlf) in enumerate([('>chr_a test kaydi 1', 60, False), ('>chr_b|ikinci kayit', 80, True), ('>c', 70, False)]):
    s = list(kaynak[k * 60000:(k + 1) * 60000])
    for _ in range(8):                                    # küçük harf blokları
        i = random.randrange(len(s)); j = min(len(s), i + random.randint(50, 3000))
        s[i:j] = [c.lower() for c in s[i:j]]
    for _ in range(3):                                    # N blokları
        i = random.randrange(len(s)); s[i:i + random.randint(1, 500)] = 'N' * random.randint(1, 500)
    for _ in range(5):                                    # IUPAC harfleri
        s[random.randrange(len(s))] = random.choice('RYKMSWBDHV')
    s = ''.join(s)
    e = '\r\n' if crlf else '\n'
    satir = [bas] + [s[i:i + gen] for i in range(0, len(s), gen)] + ([''] if k < 2 else [])
    parcalar.append(e.join(satir) + (e if k < 2 else ''))
yaz('t8_fasta.fa', ''.join(parcalar))
yaz('t9_protein.fa', ''.join('>p%d insan proteini\n' % i + '\n'.join(
    ''.join(random.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(60)) for _ in range(random.randint(1, 8))) + '\n'
    for i in range(60)))
with open(os.path.join(d, 't10_ikili.bin'), 'wb') as f:
    f.write(bytes(random.randrange(256) for _ in range(50000)))
yaz('t11_yalniz_baslik.fa', ''.join('>kayit_%d uzunluk=0\n' % i for i in range(200)))
for ad in sorted(os.listdir(d)):
    print(ad, os.path.getsize(os.path.join(d, ad)))
