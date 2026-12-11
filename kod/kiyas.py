"""VisionC kıyas altyapısı: araç × ayar × veri setini koşar, süre/bellek/oran ölçer, geri açıp doğrular, CSV'ye yazar.

Kullanım:
  python3 -I kod/kiyas.py --veri veri --csv sonuclar/kiyas.csv \
      --setler mito,ecoli,chr21 --araclar dnacm,jarvis3@7,jarvis3@16,xz
Araç yazımı:
  dnacm                 -> dnacm zincir:TACG ir=1 (varsayılan)
  dnacm@cift:ATCG@0     -> ağaç ve IR seçimi
  jarvis3@33            -> JARVIS3 -l 33   (--jarvis yolu ya da JARVIS ortam değişkeni gerekir)
  xz                    -> xz -9e (metin üzerinde)
  visionc / visionc@24  -> VisionC varsayılan / -H 24 -K 24 -T 24
  visionc-5             -> VisionC hız seviyesi -5 (1..9; varsayılan 8)
  geco3@16              -> GeCo3 -l 16 (--geco klasörü ya da GECO ortam değişkeni)
  naf@22                -> NAF ennaf --level 22 (girdi tek kayıtlı FASTA'ya sarılır; --naf klasörü ya da NAF)
  zstd@19               -> zstd -19 --long=27 (metin üzerinde)
  bzip2                 -> bzip2 -9
Seçenekler:
  --acma-atla jarvis3   bu araç ailesinde açma/doğrulama yapılmaz (uzun koşularda zaman kazanmak için)
  --yeniden             aynı (veri, araç, ayar, sürüm) CSV'de olsa bile tekrar koşar
Her satır: zaman, veri, veri_sha, n_baz, araç, ayar, sürüm, bayt, bit/baz, sıkıştırma sn, açma sn,
           sıkıştırma MB, açma MB (en yüksek RSS), geri_acma (OK / HATA / doğrulanmadı), makine.
"""
import argparse, csv, hashlib, os, shutil, subprocess, sys, time, platform

KOD = os.path.dirname(os.path.abspath(__file__))
ALANLAR = ['zaman', 'veri', 'veri_sha', 'n_baz', 'arac', 'ayar', 'surum', 'bayt', 'bit_baz',
           'sikistirma_sn', 'acma_sn', 'sikistirma_mb', 'acma_mb', 'geri_acma', 'makine']


def sha(path, n=16):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()[:n]


def makine():
    cpu = ''
    try:
        for line in open('/proc/cpuinfo'):
            if line.startswith('model name'):
                cpu = line.split(':', 1)[1].strip(); break
    except OSError:
        cpu = platform.processor()
    ram = ''
    try:
        ram = f"{int(open('/proc/meminfo').readline().split()[1]) / 1048576:.0f}GB"
    except OSError:
        pass
    return f"{cpu} x{os.cpu_count()} {ram}"


def kos(cmd, cwd=None, stdin=None, stdout=None):
    """Komutu çalıştırır; (duvar saati sn, en yüksek RSS MB) döner. Hata olursa istisna."""
    fin = open(stdin, 'rb') if stdin else subprocess.DEVNULL
    fout = open(stdout, 'wb') if stdout else subprocess.DEVNULL
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, cwd=cwd, stdin=fin, stdout=fout, stderr=subprocess.PIPE)
    _, status, ru = os.wait4(p.pid, 0)
    t = time.perf_counter() - t0
    err = p.stderr.read().decode(errors='replace')[-500:]
    if stdin: fin.close()
    if stdout: fout.close()
    code = os.waitstatus_to_exitcode(status)
    if code != 0:
        raise RuntimeError(f"{cmd[0]} çıkış kodu {code}: {err}")
    return t, ru.ru_maxrss / 1024


# ---------------- araçlar ----------------
class Dnacm:
    aile = 'dnacm'

    def __init__(self, arg, ctx):
        parts = arg.split('@')[1:] if '@' in arg else []
        self.agac = parts[0] if len(parts) > 0 else 'zincir:TACG'
        self.ir = parts[1] if len(parts) > 1 else '1'
        self.ayar = f"{self.agac} ir={self.ir}"
        src = os.path.join(KOD, 'dnacm.c')
        self.surum = 'dnacm.c:' + sha(src, 10)
        self.bin = os.path.join(ctx['is'], f"dnacm_{sha(src, 10)}")
        if not os.path.exists(self.bin):
            subprocess.run(['gcc', '-O2', '-march=native', '-o', self.bin, src, '-lm'], check=True)

    def sikistir(self, girdi, w):
        out = os.path.join(w, 'c.dcm')
        t, m = kos([self.bin, 'c', self.agac, self.ir, girdi, out])
        return out, t, m

    def ac(self, paket, w):
        back = os.path.join(w, 'geri.seq')
        t, m = kos([self.bin, 'd', paket, back])
        return back, t, m


class Dnacm2(Dnacm):
    """dnacm v0.2: v0.1 + çoklu işaretçili, hataya toleranslı tekrar kümeleri."""
    aile = 'dnacm2'

    def __init__(self, arg, ctx):
        self.agac = arg.split('@')[1] if '@' in arg else 'cift:ATCG'
        parts = arg.split('@')[1:]
        self.agac = parts[0] if len(parts) > 0 else 'cift:ATCG'
        self.ir = parts[1] if len(parts) > 1 else '1'
        self.ayar = f"{self.agac} ir={self.ir}"
        src = os.path.join(KOD, 'dnacm2.c')
        self.surum = 'dnacm2.c:' + sha(src, 10)
        self.bin = os.path.join(ctx['is'], f"dnacm2_{sha(src, 10)}")
        if not os.path.exists(self.bin):
            subprocess.run(['gcc', '-O2', '-march=native', '-o', self.bin, src, '-lm'], check=True)


class Dnacm3(Dnacm2):
    """dnacm v0.3: v0.2 + SSE + indel toleransı + ikinci ölçek (k=20)."""
    aile = 'dnacm3'

    def __init__(self, arg, ctx):
        parts = arg.split('@')[1:]
        self.agac = parts[0] if len(parts) > 0 else 'cift:ATCG'
        self.ir = parts[1] if len(parts) > 1 else '1'
        self.ayar = f"{self.agac} ir={self.ir}"
        src = os.path.join(KOD, 'dnacm3.c')
        self.surum = 'dnacm3.c:' + sha(src, 10)
        self.bin = os.path.join(ctx['is'], f"dnacm3_{sha(src, 10)}")
        if not os.path.exists(self.bin):
            subprocess.run(['gcc', '-O2', '-march=native', '-o', self.bin, src, '-lm'], check=True)


class VisionC:
    """VisionC (kod/visionc.c). visionc -> varsayılan; visionc@24 -> -H 24 -K 24 -T 24; visionc-5 -> seviye -5.
    Derleme: gcc -O3 -march=native (çıktı derlemeden bağımsız: kodlama yolu tamsayı)."""
    aile = 'visionc'

    def __init__(self, arg, ctx):
        bas, *parts = arg.split('@')
        self.bit = parts[0] if parts else ''
        self.sev = bas.split('-')[1] if '-' in bas else ''
        self.ek = (['-' + self.sev] if self.sev else []) + (['-H', self.bit, '-K', self.bit, '-T', self.bit] if self.bit else [])
        self.ayar = ' '.join(x for x in [f"-{self.sev}" if self.sev else '', f"H/K/T={self.bit}" if self.bit else ''] if x) or 'varsayilan'
        src = os.path.join(KOD, 'visionc.c')
        self.surum = 'visionc.c:' + sha(src, 10)
        self.bin = os.path.join(ctx['is'], f"visionc_{sha(src, 10)}")
        if not os.path.exists(self.bin):
            subprocess.run(['gcc', '-O3', '-march=native', '-o', self.bin, src], check=True)

    def sikistir(self, girdi, w):
        out = os.path.join(w, 'x.vc')
        t, m = kos([self.bin, 'c', '-q'] + self.ek + [girdi, out])
        return out, t, m

    def ac(self, paket, w):
        back = os.path.join(w, 'geri.seq')
        t, m = kos([self.bin, 'd', '-q', paket, back])
        return back, t, m


class Jarvis3:
    aile = 'jarvis3'

    def __init__(self, arg, ctx):
        self.seviye = arg.split('@')[1]
        self.ayar = f"-l {self.seviye}"
        self.bin = ctx['jarvis']
        if not self.bin or not os.path.exists(self.bin):
            sys.exit("JARVIS3 yolu yok: --jarvis ya da JARVIS=... verin (kod/jarvis3_kur.sh)")
        d = os.path.dirname(os.path.dirname(os.path.abspath(self.bin)))
        try:
            c = subprocess.run(['git', '-C', d, 'rev-parse', '--short=10', 'HEAD'], capture_output=True, text=True).stdout.strip()
        except OSError:
            c = ''
        self.surum = 'jarvis3:' + (c or sha(self.bin, 10))

    def sikistir(self, girdi, w):
        f = os.path.join(w, 'x.seq')
        os.link(girdi, f) if os.stat(girdi).st_dev == os.stat(w).st_dev else shutil.copy(girdi, f)
        t, m = kos([self.bin, '-f', '-l', self.seviye, 'x.seq'], cwd=w)
        os.remove(f)
        return os.path.join(w, 'x.seq.jc'), t, m

    def ac(self, paket, w):
        t, m = kos([self.bin, '-f', '-d', os.path.basename(paket)], cwd=w)
        return paket + '.jd', t, m


class Xz:
    aile = 'xz'

    def __init__(self, arg, ctx):
        self.ayar = '-9e'
        v = subprocess.run(['xz', '--version'], capture_output=True, text=True).stdout.split('\n')[0]
        self.surum = v.replace(' ', '_')

    def sikistir(self, girdi, w):
        out = os.path.join(w, 'x.xz')
        t, m = kos(['xz', '-9e', '-T1', '-c'], stdin=girdi, stdout=out)
        return out, t, m

    def ac(self, paket, w):
        back = os.path.join(w, 'geri.seq')
        t, m = kos(['xz', '-d', '-c'], stdin=paket, stdout=back)
        return back, t, m


class GeCo3:
    aile = 'geco3'

    def __init__(self, arg, ctx):
        self.seviye = arg.split('@')[1]
        self.ayar = f"-l {self.seviye}"
        d = ctx['geco']
        self.co, self.de = os.path.join(d, 'GeCo3'), os.path.join(d, 'GeDe3')
        if not os.path.exists(self.co):
            sys.exit("GeCo3 yok: --geco klasörü ya da GECO=... verin")
        c = subprocess.run(['git', '-C', d, 'rev-parse', '--short=10', 'HEAD'], capture_output=True, text=True).stdout.strip()
        self.surum = 'geco3:' + (c or sha(self.co, 10))

    def sikistir(self, girdi, w):
        f = os.path.join(w, 'x.seq')
        shutil.copy(girdi, f)
        t, m = kos([self.co, '-F', '-l', self.seviye, 'x.seq'], cwd=w)
        os.remove(f)
        return os.path.join(w, 'x.seq.co'), t, m

    def ac(self, paket, w):
        t, m = kos([self.de, '-F', os.path.basename(paket)], cwd=w)
        return os.path.join(w, 'x.seq.de'), t, m


class Naf:
    """NAF (Kryukov): 4 bit/baz + zstd. Girdi tek kayıtlı FASTA'ya sarılır (">x" + dizi); açılan FASTA'dan dizi geri alınır."""
    aile = 'naf'

    def __init__(self, arg, ctx):
        self.seviye = arg.split('@')[1]
        self.ayar = f"--level {self.seviye}"
        d = ctx['naf']
        self.en, self.un = os.path.join(d, 'ennaf', 'ennaf'), os.path.join(d, 'unnaf', 'unnaf')
        if not os.path.exists(self.en):
            sys.exit("NAF yok: --naf klasörü ya da NAF=... verin")
        c = subprocess.run(['git', '-C', d, 'rev-parse', '--short=10', 'HEAD'], capture_output=True, text=True).stdout.strip()
        self.surum = 'naf:' + (c or sha(self.en, 10))

    def sikistir(self, girdi, w):
        fa = os.path.join(w, 'x.fa')
        with open(fa, 'wb') as o, open(girdi, 'rb') as i:
            o.write(b'>x\n'); shutil.copyfileobj(i, o); o.write(b'\n')
        out = os.path.join(w, 'x.naf')
        t, m = kos([self.en, '--level', self.seviye, '--line-length', '0', '--temp-dir', w, '-o', out, fa])
        os.remove(fa)
        return out, t, m

    def ac(self, paket, w):
        back = os.path.join(w, 'geri.seq')
        t, m = kos([self.un, '--sequences', '-o', back, paket])
        with open(back, 'rb') as f:              # --sequences: dizi + satır sonu
            v = f.read().rstrip(b'\n')
        with open(back, 'wb') as f:
            f.write(v)
        return back, t, m


class Zstd:
    aile = 'zstd'

    def __init__(self, arg, ctx):
        self.seviye = arg.split('@')[1] if '@' in arg else '19'
        self.ayar = f"-{self.seviye} --long=27"
        v = subprocess.run(['zstd', '--version'], capture_output=True, text=True).stdout.strip()
        self.surum = v.split(',')[0].replace(' ', '_').replace('***', '').strip('_')

    def sikistir(self, girdi, w):
        out = os.path.join(w, 'x.zst')
        t, m = kos(['zstd', f'-{self.seviye}', '--long=27', '-T1', '-q', '-c'] + (['--ultra'] if int(self.seviye) > 19 else []), stdin=girdi, stdout=out)
        return out, t, m

    def ac(self, paket, w):
        back = os.path.join(w, 'geri.seq')
        t, m = kos(['zstd', '-d', '--long=27', '-q', '-c'], stdin=paket, stdout=back)
        return back, t, m


class Bzip2:
    aile = 'bzip2'

    def __init__(self, arg, ctx):
        self.ayar = '-9'
        v = subprocess.run(['bzip2', '--help'], capture_output=True, text=True).stderr.split('\n')[0]
        self.surum = v.split(',')[1].strip().replace(' ', '_') if ',' in v else 'bzip2'

    def sikistir(self, girdi, w):
        out = os.path.join(w, 'x.bz2')
        t, m = kos(['bzip2', '-9', '-c'], stdin=girdi, stdout=out)
        return out, t, m

    def ac(self, paket, w):
        back = os.path.join(w, 'geri.seq')
        t, m = kos(['bzip2', '-d', '-c'], stdin=paket, stdout=back)
        return back, t, m


ARACLAR = {'visionc': VisionC, 'geco3': GeCo3, 'naf': Naf, 'zstd': Zstd, 'bzip2': Bzip2, 'dnacm': Dnacm, 'dnacm2': Dnacm2, 'dnacm3': Dnacm3, 'jarvis3': Jarvis3, 'xz': Xz}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--veri', required=True)
    ap.add_argument('--csv', required=True)
    ap.add_argument('--setler', required=True)
    ap.add_argument('--araclar', required=True)
    ap.add_argument('--jarvis', default=os.environ.get('JARVIS', ''))
    ap.add_argument('--geco', default=os.environ.get('GECO', ''))
    ap.add_argument('--naf', default=os.environ.get('NAF', ''))
    ap.add_argument('--acma-atla', default='')
    ap.add_argument('--yeniden', action='store_true')
    ap.add_argument('--is', dest='isdir', default='/tmp/visionc_kiyas', help='geçici çalışma klasörü')
    a = ap.parse_args()

    isdir = a.isdir
    os.makedirs(isdir, exist_ok=True)
    ctx = {'is': isdir, 'jarvis': a.jarvis, 'geco': a.geco, 'naf': a.naf}
    atla = set(x for x in a.acma_atla.split(',') if x)
    mak = makine()

    eski = set()
    if os.path.exists(a.csv):
        for r in csv.DictReader(open(a.csv)):
            eski.add((r['veri_sha'], r['arac'], r['ayar'], r['surum']))
    else:
        os.makedirs(os.path.dirname(os.path.abspath(a.csv)), exist_ok=True)
        with open(a.csv, 'w', newline='') as f:
            csv.writer(f).writerow(ALANLAR)

    araclar = []
    for t in a.araclar.split(','):
        ad = t.split('@')[0].split('-')[0]
        if ad not in ARACLAR:
            sys.exit(f"bilinmeyen araç: {ad}")
        araclar.append(ARACLAR[ad](t, ctx))

    for s in a.setler.split(','):
        girdi = os.path.abspath(os.path.join(a.veri, s + '.seq'))
        n = os.path.getsize(girdi)
        vsha = sha(girdi)
        for ar in araclar:
            if (vsha, ar.aile, ar.ayar, ar.surum) in eski and not a.yeniden:
                print(f"[atlandı, CSV'de var] {s} {ar.aile} {ar.ayar}", flush=True)
                continue
            w = os.path.join(isdir, f"{s}_{ar.aile}_{ar.ayar}".replace('/', '').replace('=', '').replace(' ', ''))
            shutil.rmtree(w, ignore_errors=True); os.makedirs(w)
            paket, ts, ms = ar.sikistir(girdi, w)
            b = os.path.getsize(paket)
            ta = ma = ''
            durum = 'doğrulanmadı'
            if ar.aile not in atla:
                back, ta, ma = ar.ac(paket, w)
                durum = 'OK' if sha(back, 64) == sha(girdi, 64) else 'HATA'
                ta, ma = f"{ta:.1f}", f"{ma:.0f}"
            r = [time.strftime('%Y-%m-%d %H:%M'), s, vsha, n, ar.aile, ar.ayar, ar.surum, b, f"{8 * b / n:.4f}",
                 f"{ts:.1f}", ta, f"{ms:.0f}", ma, durum, mak]
            with open(a.csv, 'a', newline='') as f:
                csv.writer(f).writerow(r)
            print(f"{s:10s} {ar.aile:8s} {ar.ayar:18s} {8 * b / n:.4f} bit/baz  {ts:7.1f} sn  {ms:5.0f} MB  {durum}", flush=True)
            shutil.rmtree(w, ignore_errors=True)


if __name__ == '__main__':
    main()
