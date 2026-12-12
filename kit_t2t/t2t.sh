#!/usr/bin/env bash
# VisionC T2T kiti: JARVIS3'ün yayımlanmış T2T sonucunu (HumanGenome Run56: 539.129.963 bayt, 1,384 bit/baz)
# kendi makinende tekrar üretir ve VisionC'yi JARVIS3'ün ölçülen tepe belleğiyle aynı bütçede çalıştırır.
# WSL2 Ubuntu (veya herhangi bir Ubuntu/Debian) içinde çalışır. Windows'ta BASLAT.bat bunu çağırır.
#
# Kullanım: bash t2t.sh [hepsi|kur|test|veri|jarvis_c|visionc|jarvis_d|rapor]
#   hepsi = kur -> test -> veri -> jarvis_c -> visionc (her seviye: sıkıştır + aç) -> jarvis_d   (biten adımlar atlanır)
# Ortam: VC_IS=çalışma klasörü (varsayılan ~/visionc_t2t), VC_APT=0 paket kurulumunu atlar,
#        VC_BUTCE=bayt (VisionC bütçesi; varsayılan JARVIS3'ün ölçülen tepe belleği, yoksa 13,7e9),
#        VC_SEVIYE="7" (sırayla koşulacak VisionC seviyeleri; 7 varsayılan seviye; "7 9" ile en yüksek oran da)
set -euo pipefail
KITSURUM=3   # 1: VisionC 0.4 (Aralık 7); 2: VisionC 0.10.1 + seviyeler; 3: VisionC 0.11 (seviye 0, yeni numaralar)
KIT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
W="${VC_IS:-$HOME/visionc_t2t}"
SONUC="$KIT/sonuc"
mkdir -p "$W/bin" "$SONUC"
SEVIYELER="${VC_SEVIYE:-7}"
for s in $SEVIYELER; do case "$s" in [03-9]) ;; *) echo "VC_SEVIYE yalniz 0 ve 3-9 olabilir (1 ve 2 henuz yok): $SEVIYELER"; exit 1 ;; esac; done
J="$W/bin/JARVIS3_2024"
V="$W/bin/visionc"
JCOMMIT=077f7aa339142d956d8ddd71a6ff90ddf11b3d66   # cobilab/jarvis3, 2024-05-10: Run56 yayımlandığı tarihteki sürüm
URL=https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
JARGS=(-lr 0.01 -hs 248 -cm 1:1:0:0.9/0:0:0:0 -cm 3:1:0:0.9/0:0:0:0 -cm 6:1:0:0.9/0:0:0:0 -cm 9:1:0:0.9/0:0:0:0
       -cm 11:10:1:0.9/0:0:0:0 -cm 14:200:1:0.9/1:10:1:0.9 -rm 300:14:0.88:7:0.85:0:0.01:4
       -rm 300:14:0.88:7:0.85:2:0.01:4 -rm 500:12:0.88:7:0.85:0:0.01:15)   # Run56 ile birebir

log() { echo "[$(date '+%F %T')] $*" | tee -a "$W/gunluk.txt"; }
bitti() { [ -f "$W/.bitti_$1" ]; }
# eski kitin (VisionC 0.4) izleri: VisionC yeniden derlenir ve test edilir; JARVIS3 ve veri adımları korunur
if [ -f "$W/.bitti_kur" ] && [ "$(cat "$W/.kit_surum" 2>/dev/null || echo 1)" != "$KITSURUM" ]; then
    rm -f "$W/.bitti_kur" "$W/.bitti_test" "$W/.bitti_visionc"
fi
echo "$KITSURUM" > "$W/.kit_surum"
isaretle() { touch "$W/.bitti_$1"; cp -f "$W/gunluk.txt" "$SONUC/gunluk.txt" 2>/dev/null || true; }
hata() { log "HATA: $*"; cp -f "$W/gunluk.txt" "$SONUC/gunluk.txt" 2>/dev/null || true; exit 1; }

# süre + tepe bellek ölçer (/usr/bin/time gerekmez): olc cikti.txt komut...
cat > "$W/olc.py" <<'EOF'
import resource, subprocess, sys, time
out = sys.argv[1]; cmd = sys.argv[2:]
t = time.time(); r = subprocess.call(cmd); dt = time.time() - t
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
open(out, 'w').write(f"cikis={r} sure_s={dt:.1f} tepe_kb={ru.ru_maxrss}\n")
sys.exit(r)
EOF
olc() { local out=$1; shift; python3 "$W/olc.py" "$out" "$@"; }

adim_kur() {
    if bitti kur; then return 0; fi
    if [ "${VC_APT:-1}" = 1 ]; then
        log "kur: Ubuntu paketleri kuruluyor (sudo şifren istenebilir)"
        sudo apt-get update -qq || hata "apt-get update"
        sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq build-essential git seqtk wget python3 > /dev/null || hata "paket kurulumu"
    fi
    if [ ! -x "$J" ]; then
        log "kur: JARVIS3 (Mayıs 2024, ${JCOMMIT:0:7}) indiriliyor ve derleniyor"
        rm -rf "$W/jarvis3_src"
        git clone -q https://github.com/cobilab/jarvis3 "$W/jarvis3_src" || hata "JARVIS3 indirilemedi"
        git -C "$W/jarvis3_src" checkout -q "$JCOMMIT" || hata "JARVIS3 sürümü bulunamadı"
        make -s -C "$W/jarvis3_src/src" > "$W/jarvis3_make.log" 2>&1 || hata "JARVIS3 derlenemedi (bkz. $W/jarvis3_make.log)"
        cp "$W/jarvis3_src/src/JARVIS3" "$J"
    fi
    # VisionC: tamsayı çekirdek, her derleyici/işlemcide aynı dosyayı üretir; -march=native yalnız hız içindir
    log "kur: VisionC derleniyor"
    gcc -O3 -march=native -o "$V" "$KIT/visionc.c" 2> "$W/visionc_derle.log" ||
        gcc -O2 -o "$V" "$KIT/visionc.c" 2>> "$W/visionc_derle.log" || hata "VisionC derlenemedi (bkz. $W/visionc_derle.log)"
    { echo "tarih: $(date '+%F %T')"; echo "JARVIS3: $JCOMMIT"; echo "VisionC: $("$V" 2>&1 | head -1)";
      echo "gcc: $(gcc --version | head -1)"; echo "cekirdek: $(uname -r)";
      lscpu | grep -E 'Model name|^CPU\(s\)' || true; free -g | head -2; } > "$SONUC/makine.txt"
    isaretle kur
}

adim_test() {
    if bitti test; then return 0; fi
    adim_kur
    log "test: 3 MB yapay dizide iki aracı sıkıştır/aç/karşılaştır (birkaç dakika)"
    local T="$W/test"; rm -rf "$T"; mkdir -p "$T"
    python3 - "$T/t.seq" <<'EOF'
import random, sys
random.seed(7); b = 'ACGT'; tc = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
s = [random.choice(b) for _ in range(400000)]
while len(s) < 3000000:
    i = random.randrange(len(s) - 5000); seg = s[i:i + random.randrange(200, 5000)]
    seg = [c if random.random() > 0.02 else random.choice(b) for c in seg]
    if random.random() < 0.3: seg = [tc[c] for c in reversed(seg)]
    s += seg + [random.choice(b) for _ in range(random.randrange(0, 300))]
open(sys.argv[1], 'w').write(''.join(s[:3000000]))
EOF
    if ! (cd "$T" && olc j_c.txt "$J" "${JARGS[@]}" t.seq > j_c.log 2>&1 && olc j_d.txt "$J" -d t.seq.jc > j_d.log 2>&1 && cmp -s t.seq.jc.jd t.seq); then
        hata "test: JARVIS3 çalışmadı (bkz. $T)"; fi
    local vb=""
    for s in $SEVIYELER; do
        if ! (cd "$T" && olc v${s}_c.txt "$V" c -q -$s -M 2G t.seq t$s.vc > v${s}_c.log 2>&1 &&
              olc v${s}_d.txt "$V" d -q t$s.vc t$s.geri > v${s}_d.log 2>&1 && cmp -s t$s.geri t.seq); then
            hata "test: VisionC -$s çalışmadı (bkz. $T)"; fi
        vb="$vb, VisionC -$s $(stat -c %s "$T/t$s.vc") bayt"
    done
    log "test: GEÇTİ (JARVIS3 $(stat -c %s "$T/t.seq.jc") bayt$vb; hepsi birebir geri açıldı)"
    isaretle test
}

adim_veri() {
    if bitti veri; then return 0; fi
    adim_kur
    local bos; bos=$(df -BG --output=avail "$W" | tail -1 | tr -dc 0-9)
    if [ "${bos:-0}" -lt 12 ]; then log "UYARI: $W altında boş yer ${bos} GB; en az 12 GB önerilir"; fi
    log "veri: chm13v2.0.fa.gz indiriliyor (yaklaşık 1 GB, T2T resmi deposu, Run56 ile aynı adres)"
    wget -c -q --show-progress -O "$W/chm13v2.0.fa.gz" "$URL" || hata "indirme"
    log "veri: ön işleme (Run56 ile aynı: seqtk seq -U | tr -d -c ACGT)"
    seqtk seq -U "$W/chm13v2.0.fa.gz" | tr -d -c "ACGT" > "$W/HS.seq" || hata "ön işleme"
    { echo "chm13v2.0.fa.gz sha256: $(sha256sum "$W/chm13v2.0.fa.gz" | cut -d' ' -f1)";
      echo "chm13v2.0.fa.gz bayt: $(stat -c %s "$W/chm13v2.0.fa.gz")";
      echo "HS.seq baz: $(stat -c %s "$W/HS.seq")  (HumanGenome tablosu: 3117292120)"; } > "$SONUC/veri.txt"
    log "veri: hazır, $(stat -c %s "$W/HS.seq") baz"
    isaretle veri
}

adim_jarvis_c() {
    if bitti jarvis_c; then return 0; fi
    adim_veri
    log "JARVIS3 sıkıştırma başladı (Run56 ayarları; yayımlanan süre 641 dk)"
    (cd "$W" && olc "$W/jarvis_c.txt" "$J" "${JARGS[@]}" HS.seq > "$W/jarvis_c.log" 2>&1) || hata "JARVIS3 sıkıştırma (bkz. $W/jarvis_c.log)"
    log "JARVIS3 sıkıştırma bitti: $(stat -c %s "$W/HS.seq.jc") bayt; $(cat "$W/jarvis_c.txt")"
    isaretle jarvis_c; rapor
}

adim_visionc() {   # adim_visionc <seviye>
    local s=$1
    if bitti visionc$s; then return 0; fi
    adim_veri
    local butce="${VC_BUTCE:-}"
    if [ -z "$butce" ] && [ -f "$W/jarvis_c.txt" ]; then
        butce=$(( $(sed -n 's/.*tepe_kb=\([0-9]*\).*/\1/p' "$W/jarvis_c.txt") * 1024 )); fi
    butce="${butce:-13700000000}"
    echo "$butce" > "$W/visionc_butce.txt"
    log "VisionC -$s sıkıştırma başladı (bellek bütçesi $butce bayt)"
    (cd "$W" && olc "$W/visionc${s}_c.txt" "$V" c -$s -M "$butce" HS.seq HS$s.vc > "$W/visionc${s}_c.log" 2>&1) ||
        hata "VisionC -$s sıkıştırma (bkz. $W/visionc${s}_c.log)"
    log "VisionC -$s sıkıştırma bitti: $(stat -c %s "$W/HS$s.vc") bayt; açma başladı"
    (cd "$W" && olc "$W/visionc${s}_d.txt" "$V" d HS$s.vc HS$s.vc.geri > "$W/visionc${s}_d.log" 2>&1) ||
        hata "VisionC -$s açma (bkz. $W/visionc${s}_d.log)"
    if cmp -s "$W/HS$s.vc.geri" "$W/HS.seq"; then echo OK > "$W/visionc${s}_cmp.txt"; else echo FARKLI > "$W/visionc${s}_cmp.txt"; fi
    rm -f "$W/HS$s.vc.geri"
    log "VisionC -$s bitti, doğrulama: $(cat "$W/visionc${s}_cmp.txt")"
    isaretle visionc$s; rapor
}

adim_jarvis_d() {
    if bitti jarvis_d; then return 0; fi
    adim_jarvis_c
    log "JARVIS3 açma başladı"
    (cd "$W" && olc "$W/jarvis_d.txt" "$J" -d HS.seq.jc > "$W/jarvis_d.log" 2>&1) || hata "JARVIS3 açma (bkz. $W/jarvis_d.log)"
    if cmp -s "$W/HS.seq.jc.jd" "$W/HS.seq"; then echo OK > "$W/jarvis_cmp.txt"; else echo FARKLI > "$W/jarvis_cmp.txt"; fi
    rm -f "$W/HS.seq.jc.jd"
    log "JARVIS3 açma bitti, doğrulama: $(cat "$W/jarvis_cmp.txt")"
    isaretle jarvis_d; rapor
}

rapor() {
    python3 - "$W" "$SEVIYELER" > "$SONUC/T2T_SONUC.txt" <<'EOF'
import os, re, sys
W, SEV = sys.argv[1], sys.argv[2].split()
def oku(f):
    p = os.path.join(W, f)
    return dict(kv.split('=', 1) for kv in open(p).read().split()) if os.path.exists(p) else {}
def boy(f):
    p = os.path.join(W, f); return os.path.getsize(p) if os.path.exists(p) else None
def txt(f):
    p = os.path.join(W, f); return open(p).read().strip() if os.path.exists(p) else '-'
n = boy('HS.seq') or 0
print('T2T (CHM13 v2.0) sonuçları — VisionC T2T kiti')
print(f'Dizi: {n:,} baz (HumanGenome tablosu: 3,117,292,120)\n')
def surum():
    for s in SEV:
        p = os.path.join(W, f'visionc{s}_c.log')
        if os.path.exists(p):
            m = re.search(r'VisionC (\S+) \|', open(p, errors='replace').read())
            if m: return m.group(1)
    return '?'
def tablolar(s):
    p = os.path.join(W, f'visionc{s}_c.log')
    if not os.path.exists(p): return None
    m = re.search(r'tablolar: (.*?) \| plan ([0-9.]+) GB', open(p, errors='replace').read())
    return f'-{s}: {m.group(1)}, plan {m.group(2)} GB' if m else None
print(f"{'araç':<26}{'bayt':>14}{'bit/baz':>9}{'sıkıştırma':>12}{'açma':>10}{'tepe RAM':>10}  doğrulama")
satirlar = [('JARVIS3 (Run56, 2024)', 'HS.seq.jc', 'jarvis_c.txt', 'jarvis_d.txt', 'jarvis_cmp.txt')]
satirlar += [(f'VisionC {surum()} -{s}', f'HS{s}.vc', f'visionc{s}_c.txt', f'visionc{s}_d.txt', f'visionc{s}_cmp.txt') for s in SEV]
for ad, z, c, d, k in satirlar:
    b, C, D = boy(z), oku(c), oku(d)
    if b is None and not C: continue
    bpb = f'{8 * b / n:.4f}' if b and n else '-'
    sc = f"{float(C['sure_s']) / 60:.0f} dk" if 'sure_s' in C else '-'
    sd = f"{float(D['sure_s']) / 60:.0f} dk" if 'sure_s' in D else '-'
    ram = max(int(C.get('tepe_kb', 0)), int(D.get('tepe_kb', 0))) / 1024 ** 2
    print(f"{ad:<26}{(f'{b:,}' if b else '-'):>14}{bpb:>9}{sc:>12}{sd:>10}{(f'{ram:.1f} GB' if ram else '-'):>10}  {txt(k)}")
print('\nYayımlanan (HumanGenome README): JARVIS3 Run56 539,129,963 bayt = 1.384, 641 dk, 13.7 GB (i7-6700);')
print('JARVIS3 1.381 satırının betiği/süresi/RAM bilgisi yok. VisionC bütçesi (bayt): ' + txt('visionc_butce.txt'))
tb = [t for t in (tablolar(s) for s in SEV) if t]
if tb: print('VisionC tablo boyları (bit): ' + '; '.join(tb))
EOF
    cp -f "$W/gunluk.txt" "$SONUC/gunluk.txt" 2>/dev/null || true
    cat "$SONUC/T2T_SONUC.txt"
}

case "${1:-hepsi}" in
    hepsi)    adim_kur; adim_test; adim_veri; adim_jarvis_c
              for s in $SEVIYELER; do adim_visionc "$s"; done
              adim_jarvis_d
              log "HEPSİ BİTTİ"; rapor ;;
    kur)      adim_kur ;;
    test)     adim_test ;;
    veri)     adim_veri ;;
    jarvis_c) adim_jarvis_c ;;
    visionc)  for s in $SEVIYELER; do adim_visionc "$s"; done ;;
    jarvis_d) adim_jarvis_d ;;
    rapor)    rapor ;;
    *) echo "kullanım: bash t2t.sh [hepsi|kur|test|veri|jarvis_c|visionc|jarvis_d|rapor]"; exit 1 ;;
esac
