#!/usr/bin/env bash
# VisionC T2T kiti: JARVIS3'ün yayımlanmış T2T sonucunu (HumanGenome Run56: 539.129.963 bayt, 1,384 bit/baz)
# kendi makinende tekrar üretir ve VisionC'yi JARVIS3'ün tepe belleğiyle aynı bütçede çalıştırır (VisionC önce koşarsa
# Run56'nın yayımlanan 13,7 GB'ı, JARVIS3 önce koşmuşsa onun bu makinede ölçülen tepe belleği).
# WSL2 Ubuntu (veya herhangi bir Ubuntu/Debian) içinde çalışır. Windows'ta BASLAT.bat bunu çağırır.
#
# Kullanım: bash t2t.sh [hepsi|hiz|kur|test|veri|vc_c|vc_d|jarvis_c|jarvis_d|visionc|rapor]
#   Dört ayrı iş (her biri tek başına koşturulabilir; biten işler atlanır, eksik ön adımlar önce yapılır):
#     vc_c     = VisionC sıkıştırma (her seviye)        vc_d     = VisionC açma + karşılaştırma
#     jarvis_c = JARVIS3 sıkıştırma (Run56 ayarları)     jarvis_d = JARVIS3 açma + karşılaştırma
#   hepsi = kur -> test -> veri -> vc_c -> vc_d -> jarvis_c -> jarvis_d   (visionc = vc_c + vc_d)
#   hiz   = kur -> test -> veri, sonra iki aracı T2T'de birkaç dakika koşturup bu makinedeki hızlarından süreyi tahmin eder
#   Uzun adımlarda dakikada bir ilerleme satırı: yüzde, hız, adımın kalan süresi, kitin tahmini bitişi (sonuc/ILERLEME.txt).
# Ortam: VC_IS=çalışma klasörü (varsayılan ~/visionc_t2t), VC_APT=0 paket kurulumunu atlar,
#        VC_BUTCE=bayt (VisionC bütçesi; varsayılan JARVIS3'ün bu makinede ölçülen tepe belleği, yoksa 13,7e9),
#        VC_SEVIYE="7" (sırayla koşulacak VisionC seviyeleri; 7 varsayılan seviye; "7 9" ile en yüksek oran da),
#        VC_HIZ_SN=150 (hız testinde araç başına saniye)
set -euo pipefail
KITSURUM=5   # 1: VisionC 0.4 (Aralık 7); 2: VisionC 0.10.1 + seviyeler; 3: VisionC 0.11; 4: VisionC 0.11.1 + ilerleme ve hız testi;
             # 5: dört ayrı iş (VisionC sıkıştır / aç, JARVIS3 sıkıştır / aç), VisionC önce
KIT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Yalnız bu bilgisayarın WSL'inde koşar: SSH ile bağlı olunan uzak bir makinede (ör. bir projenin geliştirme sunucusu)
# yanlışlıkla 13,7 GB / saatlerce çalışmasın. Bilerek başka bir Linux'ta çalıştırmak için: VC_YEREL=1
if [ "${VC_YEREL:-0}" != 1 ]; then
    if ! grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null || [ -n "${SSH_CONNECTION:-}${SSH_CLIENT:-}" ]; then
        echo "DURDU: burası bu bilgisayarın WSL'i değil gibi görünüyor (makine: $(hostname), çekirdek: $(uname -r)$([ -n "${SSH_CONNECTION:-}" ] && echo ', SSH bağlantısı içinde'))."
        echo "Uzak bir sunucuya bağlıysan çık ve kiti Windows'ta HIZ_TESTI.bat / BASLAT.bat ile başlat."
        echo "Bu makinede bilerek çalıştırmak istiyorsan: VC_YEREL=1 bash t2t.sh ..."
        exit 1
    fi
fi
echo "Çalıştığı yer: $(hostname) · $(grep -qi microsoft /proc/sys/kernel/osrelease 2>/dev/null && echo WSL || echo 'WSL değil (VC_YEREL=1)') · $(nproc) çekirdek · $(free -g | awk '/^Mem:/{print $2}') GB bellek (WSL sınırı)"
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

log() { echo "[$(date '+%F %T')] $*" | tee -a "$W/gunluk.txt"; cp -f "$W/gunluk.txt" "$SONUC/gunluk.txt" 2>/dev/null || true; }
bitti() { [ -f "$W/.bitti_$1" ]; }
# kitteki VisionC kaynağı derlenmiş ikiliden farklı bir sürümse (eski kit): VisionC yeniden derlenir ve test edilir,
# VisionC sonuçları yeniden üretilir; JARVIS3 ve veri adımları korunur. Aynı sürümse kurulum ve test tekrarlanmaz.
VC_KAYNAK_SURUM=$(sed -n 's/^#define SURUM "\(.*\)".*/\1/p' "$KIT/visionc.c")
if [ -f "$W/.bitti_kur" ]; then
    vc_ikili=$( { "$V" 2>&1 || true; } | head -1 )
    case "$vc_ikili" in
        "VisionC $VC_KAYNAK_SURUM -"*) ;;
        *) rm -f "$W/.bitti_kur" "$W/.bitti_test" "$W"/.bitti_visionc* "$W"/.bitti_vc_c* ;;
    esac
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

# ilerleme ve hız ölçümü. JARVIS3 ilerleme yazmaz ama sıkıştırırken girdiyi baştan sona sırayla okur: okuma konumu
# (/proc/PID/fdinfo) ilerlemedir; açarken yazdığı dosyanın boyu. VisionC binde bir ilerleme satırı yazar (günlükten okunur).
cat > "$W/izle.py" <<'EOF'
import json, os, re, signal, subprocess, sys, time
GUN = ['Pzt', 'Sal', 'Çar', 'Per', 'Cum', 'Cmt', 'Paz']
YAYIN_J = 641 * 60                      # JARVIS3 Run56 yayımlanan sıkıştırma süresi (i7-6700), saniye
KABA_V7 = 5.5 * 3600                    # VisionC -7 kaba tahmin (kromozom ölçümlerinden büyütme), saniye
def tr(x, d=1): return f'{x:,.{d}f}'.replace(',', 'X').replace('.', ',').replace('X', '.')
def sure(s):
    if s is None: return '?'
    d = int(s / 60 + 0.5); h, m = divmod(d, 60)
    return f'{h} sa {m:02d} dk' if h else f'{m} dk'
def saat(t):
    lt = time.localtime(t); return f'{GUN[lt.tm_wday]} {lt.tm_hour:02d}:{lt.tm_min:02d}'
def bazsay(W): return os.path.getsize(os.path.join(W, 'HS.seq'))
def cocuk(p):
    try:
        for t in os.listdir(f'/proc/{p}/task'):
            c = open(f'/proc/{p}/task/{t}/children').read().split()
            if c: return int(c[0])
    except OSError: pass
    for d in os.listdir('/proc'):
        if d.isdigit():
            try:
                if int(open(f'/proc/{d}/stat').read().rsplit(')', 1)[1].split()[1]) == p: return int(d)
            except (OSError, ValueError, IndexError): pass
    return None
def canli(p):
    try: return open(f'/proc/{p}/stat').read().rsplit(')', 1)[1].split()[0] != 'Z'
    except OSError: return False
def oran(tur, pid, W, log, N):
    if tur == 'jc':
        hedef = os.path.realpath(os.path.join(W, 'HS.seq'))
        try:
            for fd in os.listdir(f'/proc/{pid}/fd'):
                try:
                    if os.path.realpath(f'/proc/{pid}/fd/{fd}') == hedef:
                        for l in open(f'/proc/{pid}/fdinfo/{fd}'):
                            if l.startswith('pos:'): return int(l.split()[1]) / N
                except OSError: pass
        except OSError: pass
        return None
    if tur == 'jd':
        p = os.path.join(os.path.dirname(log), 'HS.seq.jc.jd')
        return os.path.getsize(p) / N if os.path.exists(p) else 0.0
    try:
        with open(log, 'rb') as f:
            f.seek(max(0, os.path.getsize(log) - 8192)); t = f.read().decode('utf-8', 'replace')
    except OSError: return None
    x = None
    for m in re.finditer(r'(?:sikistirma|acma)\s+([\d.]+)%', t): x = float(m.group(1)) / 100
    return x
def egim(ornek, N):        # (t, x) örneklerinden baz/s: en küçük kareler
    o = [(t, x * N) for t, x in ornek if x]
    if len(o) < 2: return None
    mt = sum(t for t, _ in o) / len(o); mx = sum(x for _, x in o) / len(o)
    a = sum((t - mt) ** 2 for t, _ in o)
    return sum((t - mt) * (x - mx) for t, x in o) / a if a > 0 else None
def hizlar(W, N):          # bilinen hızlar (baz/s): biten adımlar > kayıtlı ölçüm > hız testi
    h = {}
    for kay in ('hiz.json', 'izle_hiz.json'):
        try: h.update(json.load(open(os.path.join(W, kay))))
        except (OSError, ValueError): pass
    def biten(f):
        try:
            d = dict(kv.split('=', 1) for kv in open(os.path.join(W, f)).read().split())
            return N / float(d['sure_s']) if d.get('cikis') == '0' else None
        except (OSError, ValueError, KeyError): return None
    for f, k in (('jarvis_c.txt', 'j'), ('jarvis_d.txt', 'j')):
        if biten(f): h[k] = biten(f)
    for f in os.listdir(W):
        m = re.fullmatch(r'visionc(\d)_[cd]\.txt', f)
        if m and biten(f): h['v' + m.group(1)] = biten(f)
    return h
def adimlar(sev):
    a = []                                # kitin sırası: VisionC sıkıştır, VisionC aç, JARVIS3 sıkıştır, JARVIS3 aç
    for s in sev: a += [('vc' + s, f'VisionC -{s} sıkıştırma', f'visionc{s}_c.txt', 'v' + s),
                        ('vd' + s, f'VisionC -{s} açma', f'visionc{s}_d.txt', 'v' + s)]
    return a + [('jc', 'JARVIS3 sıkıştırma', 'jarvis_c.txt', 'j'), ('jd', 'JARVIS3 açma', 'jarvis_d.txt', 'j')]
def plan(W, N, sev, simdiki, kalan_simdi):
    h = hizlar(W, N); satir = []; top = 0; kesin = True
    for kod, ad, f, k in adimlar(sev):
        try: bitti = 'cikis=0' in open(os.path.join(W, f)).read()
        except OSError: bitti = False
        if kod == simdiki: satir.append((ad, kalan_simdi, 'sürüyor')); top += kalan_simdi or 0; kesin &= kalan_simdi is not None; continue
        if bitti: satir.append((ad, 0, 'bitti')); continue
        if k in h: s = N / h[k]; kay = 'ölçülen hızdan'
        elif k == 'j': s = YAYIN_J; kay = 'yayımlanan süre (i7-6700)'
        elif k == 'v7': s = KABA_V7; kay = 'kaba tahmin'
        else: s = None; kay = 'bilinmiyor'; kesin = False
        satir.append((ad, s, kay)); top += s or 0
    return satir, top, kesin
def izle(W, SONUC, tur, olcpid, log, sev):
    N = bazsay(W); ad = {'jc': 'JARVIS3 sıkıştırma', 'jd': 'JARVIS3 açma'}.get(tur) or \
        (f'VisionC -{tur[2:]} ' + ('sıkıştırma' if tur[1] == 'c' else 'açma'))
    t0 = time.time(); ornek = []; sonraki = t0 + 30
    while canli(olcpid):
        time.sleep(5)
        pid = cocuk(olcpid) or olcpid; x = oran(tur[:2] if tur[0] == 'j' else 'v', pid, W, log, N)
        now = time.time()
        if x: ornek.append((now, x)); ornek = ornek[-120:]
        if now < sonraki: continue
        sonraki = now + 60; r = egim(ornek[-24:], N) if len(ornek) >= 3 else None
        if r is None and len(ornek) >= 2: r = egim(ornek, N)
        kalan = (1 - x) * N / r if (x and r) else None
        if r: 
            try:
                k = json.load(open(os.path.join(W, 'izle_hiz.json')))
            except (OSError, ValueError): k = {}
            k['j' if tur[0] == 'j' else 'v' + tur[2:]] = r; json.dump(k, open(os.path.join(W, 'izle_hiz.json'), 'w'))
        satirlar, top, kesin = plan(W, N, sev, tur, kalan)
        bas = f"[{time.strftime('%H:%M')}] {ad}: "
        if x is None: metin = bas + 'başlıyor (girdi okunuyor / tablolar hazırlanıyor)'
        elif kalan is None: metin = bas + f'%{tr(100 * x)} · hız ölçülüyor'
        else:
            metin = bas + (f'%{tr(100 * x)} · {tr(r / 1e6, 3)} M baz/s · geçen {sure(now - t0)} · bu adım ~{sure(kalan)} daha '
                           f'(bitiş {saat(now + kalan)}) · bütün işler ~{saat(now + top)}' + ('' if kesin else ' (en erken)'))
        print(metin, flush=True)
        with open(os.path.join(SONUC, 'ILERLEME.txt'), 'w') as f:
            f.write('VisionC T2T kiti — ilerleme (dakikada bir güncellenir)\n' + metin + '\n\nAdımlar (kalan süre):\n')
            for a, s, kay in satirlar: f.write(f'  {a:<24} {"bitti" if kay == "bitti" else "~" + sure(s):>14}   {"" if kay == "bitti" else kay}\n')
            f.write(f'\nBu adımın bitişi: ~{saat(now + (kalan or 0))}' + ('' if kalan else ' (hız ölçülüyor)') +
                    f'\nKalan bütün işler arka arkaya koşulursa bitiş: ~{saat(now + top)}' + ('' if kesin else ' (bilinmeyen adımlar hariç)') +
                    '\nHız genom boyunca değişir (sentromer tekrarları, dolan tablolar); tahmin ilerledikçe oturur.\n')
        with open(os.path.join(W, 'ilerleme_gunluk.txt'), 'a') as f: f.write(metin + '\n')
def kos(cmd, cwd, log, sn, tur, W, N, ad):
    lg = open(log, 'w'); t0 = time.time()
    p = subprocess.Popen(cmd, cwd=cwd, stdout=lg, stderr=subprocess.STDOUT)
    ornek = []; ilk = None; son = 0; hwm = 0
    while p.poll() is None:
        time.sleep(2); now = time.time() - t0
        x = oran(tur, p.pid, W, log, N)
        try:
            for l in open(f'/proc/{p.pid}/status'):
                if l.startswith('VmHWM:'): hwm = max(hwm, int(l.split()[1]) * 1024)
        except OSError: pass
        if x:
            if ilk is None: ilk = now
            ornek.append((now, x))
        if now - son >= 15:
            son = now; print(f'  {ad}: {int(now)} sn, ' + (f'%{tr(100 * x, 2)}' if x else 'başlıyor'), flush=True)
        if ilk is not None and now - ilk >= sn: break
        if ilk is None and now >= sn + 180: break
    erken = p.poll()
    if erken is None: p.send_signal(signal.SIGTERM)
    try: p.wait(10)
    except subprocess.TimeoutExpired: p.kill(); p.wait()
    lg.close()
    if erken not in (None, 0): return None, ilk, hwm, f'{ad} {erken} koduyla durdu (bkz. {log})'
    r = egim([o for o in ornek if o[0] >= (ilk or 0) + sn / 3], N) or egim(ornek, N)
    return r, ilk, hwm, None
def hiz(W, SONUC, sn, s, butce, J, V, jargs):
    N = bazsay(W); d = os.path.join(W, 'hiz'); os.makedirs(d, exist_ok=True)
    for f in os.listdir(d): os.remove(os.path.join(d, f))
    os.symlink(os.path.join(W, 'HS.seq'), os.path.join(d, 'HS.seq'))
    mem = 0
    for l in open('/proc/meminfo'):
        if l.startswith('MemAvailable:'): mem = int(l.split()[1]) * 1024
    rap = [f"VisionC T2T kiti — hız testi ({time.strftime('%Y-%m-%d %H:%M')})"]
    try: rap.append('İşlemci: ' + next(l.split(':', 1)[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')))
    except StopIteration: pass
    rap.append(f'WSL kullanılabilir bellek: {tr(mem / 1e9)} GB (karşılaştırma ~14 GB ister)')
    if mem < 14.5e9:
        rap.append('UYARI: bellek yetersiz. 32 GB RAM ve .wslconfig içinde memory=24GB gerekir; JARVIS3 Run56 13,7 GB kullanır.')
    print('\n'.join(rap), flush=True); basta = len(rap)
    print(f'JARVIS3 (Run56) T2T başında ~{sn} sn koşuyor...', flush=True)
    rj, ij, mj, hj = kos([J] + jargs + ['HS.seq'], d, os.path.join(d, 'jarvis.log'), sn, 'jc', W, N, 'JARVIS3')
    for f in ('HS.seq.jc',):
        if os.path.exists(os.path.join(d, f)): os.remove(os.path.join(d, f))
    print(f'VisionC -{s} aynı bütçeyle ({tr(butce / 1e9)} GB) ~{sn} sn koşuyor...', flush=True)
    rv, iv, mv, hv = kos([V, 'c', '-' + s, '-M', str(butce), 'HS.seq', 't.vc'], d, os.path.join(d, 'visionc.log'), sn, 'v', W, N, 'VisionC')
    for f in ('t.vc', 't.vc.vctmp'):
        if os.path.exists(os.path.join(d, f)): os.remove(os.path.join(d, f))
    k = {}
    if rj: k['j'] = rj
    if rv: k['v' + s] = rv
    json.dump(k, open(os.path.join(W, 'hiz.json'), 'w'))
    rap.append(f'\nHer araç T2T dizisinin başında ~{sn} sn koşturuldu; hız son {sn * 2 // 3} sn\'den. Dizi: {N:,} baz.'.replace(',', '.'))
    rap.append(f"\n{'araç':<22}{'hız (M baz/s)':>15}   tahmini süre (bütün genom)")
    tj = N / rj if rj else None; tv = N / rv if rv else None
    rap.append(f"{'JARVIS3 (Run56)':<22}{(tr(rj / 1e6, 3) if rj else '-'):>15}   sıkıştırma ~{sure(tj)}, açma ~aynı" + (f'  [{hj}]' if hj else ''))
    rap.append(f"{'VisionC -' + s:<22}{(tr(rv / 1e6, 3) if rv else '-'):>15}   sıkıştırma ~{sure(tv)}, açma ~aynı" + (f'  [{hv}]' if hv else ''))
    if tj and tv:
        bas = (iv or 0)
        top = 2 * tj + 2 * (tv + bas)
        rap.append(f'\nBütün kit (sıkıştırma + açma, iki araç): ~{sure(top)}; JARVIS3 açma adımı atlanırsa ~{sure(top - tj)}.')
        rap.append(f'Bu makine JARVIS3\'te yayımlanan ölçümün makinesinden (i7-6700, 641 dk) ~{tr(YAYIN_J / tj, 2)} kat hızlı.')
        rap.append(f'Şimdi başlasa tahmini bitiş: ~{saat(time.time() + top)} (JARVIS3 açmasız ~{saat(time.time() + top - tj)}).')
    rap.append('\nNot: ilk dakikaların hızı. Genomun geri kalanında (sentromer tekrarları, dolan tablolar) değişebilir; ±%20-30')
    rap.append('beklenir. Gerçek koşuda (BASLAT.bat) kit dakikada bir kalan süreyi yeniden hesaplar: sonuc\\ILERLEME.txt.')
    open(os.path.join(SONUC, 'HIZ_TAHMINI.txt'), 'w').write('\n'.join(rap) + '\n')
    print('\n'.join(rap[basta:]), flush=True)
if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'izle': izle(a[2], a[3], a[4], int(a[5]), a[6], a[7].split())
    elif a[1] == 'hiz': hiz(a[2], a[3], int(a[4]), a[5], int(a[6]), a[7], a[8], a[10:])
EOF
# kos_izle tur olc_dosyasi gunluk komut...: komutu ölçerek koşturur, yanında izleyiciyi çalıştırır
kos_izle() {
    local tur=$1 out=$2 lg=$3; shift 3
    (cd "$W" && exec python3 "$W/olc.py" "$out" "$@") > "$lg" 2>&1 &
    local p=$! r=0
    python3 "$W/izle.py" izle "$W" "$SONUC" "$tur" "$p" "$lg" "$SEVIYELER" &
    local ip=$!
    wait "$p" || r=$?
    kill "$ip" 2>/dev/null || true; wait "$ip" 2>/dev/null || true
    return "$r"
}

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

adim_jarvis_c() {   # 3. iş
    if bitti jarvis_c; then log "JARVIS3 sıkıştırma daha önce bitmiş: $(cat "$W/jarvis_c.txt" 2>/dev/null)"; return 0; fi
    adim_test; adim_veri
    log "JARVIS3 sıkıştırma başladı (Run56 ayarları; yayımlanan süre 641 dk)"
    kos_izle jc "$W/jarvis_c.txt" "$W/jarvis_c.log" "$J" "${JARGS[@]}" HS.seq || hata "JARVIS3 sıkıştırma (bkz. $W/jarvis_c.log)"
    log "JARVIS3 sıkıştırma bitti: $(stat -c %s "$W/HS.seq.jc") bayt; $(cat "$W/jarvis_c.txt")"
    isaretle jarvis_c; rapor
}

adim_vc_c() {   # 1. iş: adim_vc_c <seviye> — yalnız sıkıştırma
    local s=$1
    if bitti vc_c$s || bitti visionc$s; then log "VisionC -$s sıkıştırma daha önce bitmiş: $(cat "$W/visionc${s}_c.txt" 2>/dev/null)"; return 0; fi
    adim_test; adim_veri
    local butce="${VC_BUTCE:-}" kaynak="VC_BUTCE"
    if [ -z "$butce" ] && [ -f "$W/jarvis_c.txt" ]; then
        butce=$(( $(sed -n 's/.*tepe_kb=\([0-9]*\).*/\1/p' "$W/jarvis_c.txt") * 1024 )); kaynak="JARVIS3'ün bu makinede ölçülen tepe belleği"; fi
    if [ -z "$butce" ]; then butce=13700000000; kaynak="JARVIS3 Run56'nın yayımlanan tepe belleği, 13,7 GB"; fi
    echo "$butce" > "$W/visionc_butce.txt"
    log "VisionC -$s sıkıştırma başladı (bellek bütçesi $butce bayt: $kaynak)"
    kos_izle vc$s "$W/visionc${s}_c.txt" "$W/visionc${s}_c.log" "$V" c -$s -M "$butce" HS.seq HS$s.vc ||
        hata "VisionC -$s sıkıştırma (bkz. $W/visionc${s}_c.log)"
    log "VisionC -$s sıkıştırma bitti: $(stat -c %s "$W/HS$s.vc") bayt; $(cat "$W/visionc${s}_c.txt")"
    isaretle vc_c$s; rapor
}

adim_vc_d() {   # 2. iş: adim_vc_d <seviye> — açma + karşılaştırma (sıkıştırma yoksa önce o)
    local s=$1
    if bitti visionc$s; then log "VisionC -$s açma daha önce bitmiş, doğrulama: $(cat "$W/visionc${s}_cmp.txt" 2>/dev/null)"; return 0; fi
    adim_vc_c "$s"
    log "VisionC -$s açma başladı"
    kos_izle vd$s "$W/visionc${s}_d.txt" "$W/visionc${s}_d.log" "$V" d HS$s.vc HS$s.vc.geri ||
        hata "VisionC -$s açma (bkz. $W/visionc${s}_d.log)"
    if cmp -s "$W/HS$s.vc.geri" "$W/HS.seq"; then echo OK > "$W/visionc${s}_cmp.txt"; else echo FARKLI > "$W/visionc${s}_cmp.txt"; fi
    rm -f "$W/HS$s.vc.geri"
    log "VisionC -$s açma bitti, doğrulama: $(cat "$W/visionc${s}_cmp.txt"); $(cat "$W/visionc${s}_d.txt")"
    isaretle visionc$s; rapor
}

adim_jarvis_d() {   # 4. iş (sıkıştırma yoksa önce o)
    if bitti jarvis_d; then log "JARVIS3 açma daha önce bitmiş, doğrulama: $(cat "$W/jarvis_cmp.txt" 2>/dev/null)"; return 0; fi
    adim_jarvis_c
    log "JARVIS3 açma başladı"
    kos_izle jd "$W/jarvis_d.txt" "$W/jarvis_d.log" "$J" -d HS.seq.jc || hata "JARVIS3 açma (bkz. $W/jarvis_d.log)"
    if cmp -s "$W/HS.seq.jc.jd" "$W/HS.seq"; then echo OK > "$W/jarvis_cmp.txt"; else echo FARKLI > "$W/jarvis_cmp.txt"; fi
    rm -f "$W/HS.seq.jc.jd"
    log "JARVIS3 açma bitti, doğrulama: $(cat "$W/jarvis_cmp.txt")"
    isaretle jarvis_d; rapor
}

adim_hiz() {
    adim_kur; adim_test; adim_veri
    local s; s=$(echo "$SEVIYELER" | awk '{print $1}')
    local butce="${VC_BUTCE:-}"
    if [ -z "$butce" ] && [ -f "$W/jarvis_c.txt" ]; then
        butce=$(( $(sed -n 's/.*tepe_kb=\([0-9]*\).*/\1/p' "$W/jarvis_c.txt") * 1024 )); fi
    log "hız testi: iki araç T2T'de ~${VC_HIZ_SN:-150} sn koşturulup süre tahmin ediliyor (sonuc/HIZ_TAHMINI.txt)"
    python3 "$W/izle.py" hiz "$W" "$SONUC" "${VC_HIZ_SN:-150}" "$s" "${butce:-13700000000}" "$J" "$V" -- "${JARGS[@]}" ||
        hata "hız testi"
    log "hız testi bitti: $SONUC/HIZ_TAHMINI.txt"
    cp -f "$W/gunluk.txt" "$SONUC/gunluk.txt" 2>/dev/null || true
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
    hepsi)    adim_kur; adim_test; adim_veri
              for s in $SEVIYELER; do adim_vc_c "$s"; adim_vc_d "$s"; done
              adim_jarvis_c; adim_jarvis_d
              log "HEPSİ BİTTİ"; rapor ;;
    hiz)      adim_hiz ;;
    kur)      adim_kur ;;
    test)     adim_test ;;
    veri)     adim_veri ;;
    vc_c)     for s in $SEVIYELER; do adim_vc_c "$s"; done; log "İŞ BİTTİ: VisionC sıkıştırma (sıradaki: 2_VISIONC_AC.bat)" ;;
    vc_d)     for s in $SEVIYELER; do adim_vc_d "$s"; done; log "İŞ BİTTİ: VisionC açma (sıradaki: 3_JARVIS3_SIKISTIR.bat)" ;;
    visionc)  for s in $SEVIYELER; do adim_vc_c "$s"; adim_vc_d "$s"; done ;;
    jarvis_c) adim_jarvis_c; log "İŞ BİTTİ: JARVIS3 sıkıştırma (sıradaki: 4_JARVIS3_AC.bat)" ;;
    jarvis_d) adim_jarvis_d; log "İŞ BİTTİ: JARVIS3 açma (dört iş tamam)" ;;
    rapor)    rapor ;;
    *) echo "kullanım: bash t2t.sh [hepsi|hiz|kur|test|veri|vc_c|vc_d|jarvis_c|jarvis_d|visionc|rapor]"; exit 1 ;;
esac
