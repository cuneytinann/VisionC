/* visionc.c — VisionC v0.7: DNA dizileri için kayıpsız sıkıştırıcı.
 *
 * Girdi: FASTA (çok kayıtlı; başlıklar, her satır boyu, büyük/küçük harf, N ve IUPAC harfleri, CRLF, boş satırlar,
 * son satır sonunun olup olmaması) ya da düz dizi. Her bayt aynen geri gelir; dosyanın FNV-1a 64 özeti dosyada saklanır,
 * açılan içerik tutmazsa çıktı yazılmaz. DNA olmayan dosyalar (protein, ikili) genel metin modeliyle sıkıştırılır.
 *
 * DNA modeli: her baz en fazla 3 evet/hayır kararına bölünür (cift:ATCG ağacı); her kararın olasılığını 12 bağlam
 * derecesi (1..24 önceki baz), ileri ve ters-tamamlayıcı eşleşme modelleri, hataya toleranslı çoklu işaretçili tekrar
 * kümeleri (indel toleranslı) tahmin eder; üç karıştırıcı + ikinci katman, gizli katmanlı düzeltici ağ ve SSE birleştirir;
 * 32 bit aritmetik kodlayıcı kesirli bit harcar. Başlıklar, satır düzeni, istisnalar ve harf maskesi ayrı akışlardır.
 *
 * Kodlama yolunda kayan nokta yok (v0.6'dan beri): bütün model hesapları sabit noktalı tamsayı; log2/2^x/sigmoid
 * tabloları yalnız tamsayı algoritmalarla üretilir (libm kullanılmaz). Bir dosya her derleyici, her optimizasyon düzeyi
 * ve her mimaride (x86-64, ARM64, 32 bit, büyük-endian) bit bit aynı sıkıştırılır ve açılır.
 *
 * Derleme : gcc -O2 -march=native -o visionc visionc.c      (clang, -O0..-O3, -ffast-math: aynı dosya)
 * Kullanım: ./visionc c [-M 13.7G | -H 26 -K 26 -T 26] [-S 1] [-a cift:ATCG] [-i 1] [-q] girdi cikti.vc
 *           ./visionc d [-q] cikti.vc geri
 * Dosya biçimi (VSC7) aşağıda "dosya biçimi" bölümünde.
 */
#define _FILE_OFFSET_BITS 64
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifdef _WIN32
#include <io.h>
#define isatty _isatty
#ifdef _MSC_VER
#define fseeko _fseeki64
#define ftello _ftelli64
#endif
#else
#include <unistd.h>
#include <sys/mman.h>
#endif

#define SURUM "0.11.1"

/* -DZAMAN ile derlenirse bölüm bölüm işlemci döngüsü ölçümü (yalnız x86; normal derlemede kod üretmez) */
#ifdef ZAMAN
#include <x86intrin.h>
static uint64_t ZS[10], Z_;
#define ZBAS() (Z_ = __rdtsc())
#define ZBIT(k) (ZS[k] += __rdtsc() - Z_, Z_ = __rdtsc())
#else
#define ZBAS() ((void)0)
#define ZBIT(k) ((void)0)
#endif

/* ==================== tamsayı matematik (her platformda bit bit aynı) ==================== */
/* İşaretli sağa kaydırma C'de "uygulamaya bağlı"; gcc, clang ve MSVC aritmetik kaydırır (taban bölme). Başka türlü
 * davranan bir derleyici dosyayı sessizce farklı üretmesin diye derleme anında denetlenir. */
_Static_assert((-1 >> 1) == -1 && (-7 >> 1) == -4, "isaretli saga kaydirma aritmetik olmali");
_Static_assert(((int64_t)-7 >> 1) == -4 && (INT64_C(-1) >> 63) == -1, "isaretli saga kaydirma aritmetik olmali");
static inline int64_t asr64(int64_t v, int s) { return v >> s; }   /* taban(v / 2^s) */
static inline int64_t rsh64(int64_t v, int s) { return asr64(v + ((int64_t)1 << (s - 1)), s); } /* en yakına */
static inline int32_t sat32(int64_t v, int32_t lim) { v = v > lim ? lim : v; v = v < -lim ? -lim : v; return (int32_t)v; }
static inline int32_t asr32(int32_t v, int s) { return v >> s; }
static inline int clz64(uint64_t x) {                       /* x > 0 */
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_clzll(x);
#else
    int n = 0; while (!(x >> 63)) { x <<= 1; n++; } return n;
#endif
}
static int32_t LG2T[1026];    /* log2(1 + i/1024), Q24 */
static uint32_t EX2T[1026];   /* 2^(i/1024), Q30 */
static uint64_t isqrt64(uint64_t x) {                      /* taban(karekök(x)) */
    uint64_t r = 0, b = (uint64_t)1 << 62;
    while (b > x) b >>= 2;
    while (b) { if (x >= r + b) { x -= r + b; r = (r >> 1) + b; } else r >>= 1; b >>= 2; }
    return r;
}
static void mat_init(void) {
    for (int i = 0; i < 1024; i++) {                       /* log2: kare al, 2'yi geçerse böl (bit bit) */
        uint64_t v = (uint64_t)(1024 + i) << 20; int64_t r = 0;
        for (int b = 1; b <= 30; b++) {
            v = (v * v) >> 30;
            if (v >= ((uint64_t)1 << 31)) { v >>= 1; r |= (int64_t)1 << (30 - b); }
        }
        LG2T[i] = (int32_t)((r + 32) >> 6);
    }
    LG2T[1024] = LG2T[1025] = 1 << 24;
    uint64_t R[10]; R[0] = isqrt64((uint64_t)2 << 60);     /* 2^(1/2), 2^(1/4), ..., 2^(1/1024), Q30 */
    for (int k = 1; k < 10; k++) R[k] = isqrt64(R[k - 1] << 30);
    for (int i = 0; i < 1024; i++) {
        uint64_t v = (uint64_t)1 << 30;
        for (int b = 9; b >= 0; b--) if (i >> b & 1) v = (v * R[9 - b] + ((uint64_t)1 << 29)) >> 30;
        EX2T[i] = (uint32_t)v;
    }
    EX2T[1024] = EX2T[1025] = (uint32_t)1 << 31;
}
static inline int32_t lg2(uint64_t x) {                    /* log2(x), Q16; x > 0 */
    int k = 63 - clz64(x);
    uint64_t m = k >= 31 ? x >> (k - 31) : x << (31 - k);  /* [2^31, 2^32) */
    uint32_t f = (uint32_t)(m - ((uint64_t)1 << 31));
    uint32_t i = f >> 21, r = (f >> 5) & 0xffff;
    int64_t t = LG2T[i] + (((int64_t)(LG2T[i + 1] - LG2T[i]) * r) >> 16);
    return (int32_t)((((int64_t)k << 24) + t + 128) >> 8);
}
static inline uint32_t ex2(int32_t a) {                    /* 2^(a/65536), a <= 0, Q30 */
    if (a > 0) a = 0;
    if (a <= -(31 << 16)) return 0;
    int32_t ip = (int32_t)asr64(a, 16);                     /* -31..0 */
    uint32_t f = (uint32_t)(a - ip * 65536);
    uint32_t i = f >> 6, r = f & 63;
    uint64_t v = EX2T[i] + (((uint64_t)(EX2T[i + 1] - EX2T[i]) * r) >> 6);
    return (uint32_t)(v >> -ip);
}
static inline uint32_t ex2v(int32_t a) {           /* ex2 ile bit bit aynı; dallanmasız, 32 bit (SIMD'ye uygun) */
    a = a > 0 ? 0 : a;
    uint32_t sifir = a <= -(31 << 16);
    int32_t b = sifir ? 0 : a;
    int32_t ip = b >> 16;
    uint32_t f = (uint32_t)(b - ip * 65536), i = f >> 6, r = f & 63;
    uint32_t v = EX2T[i] + (((EX2T[i + 1] - EX2T[i]) * r) >> 6);
    return sifir ? 0 : v >> (uint32_t)(-ip);
}
static inline uint32_t bol3(uint32_t x) { return (uint32_t)(((uint64_t)x * 0xAAAAAAABu) >> 33); }   /* taban(x/3), her x < 2^32 */
#define LN2Q16 45426            /* ln 2, Q16 */
#define LOG2EQ16 94548          /* log2 e, Q16 */
static int16_t ST16[4096];      /* stretch: ln(p/(1-p)), Q8; p = (2i+1)/8192 */
#define SQL 3071                /* squash girdisi |x| <= 12 (Q8) */
static uint16_t SQT[2 * SQL + 1];
static inline int32_t sq(int32_t x) { if (x > SQL) x = SQL; if (x < -SQL) x = -SQL; return SQT[x + SQL]; }  /* Q16 */
static uint16_t RT[256];        /* sayaç öğrenme hızı 1/(n+1,6), Q16 */
static int16_t CNT12[256];      /* n/(n+2), Q12 */
#define SSN 4096
static uint32_t INV1[SSN + 2];  /* 1/(1 + k/64), Q24 */
static int32_t LG3;             /* log2 3, Q16 */
static void tablo_init(void) {
    static int hazir = 0;
    if (hazir) return;
    hazir = 1;
    mat_init();
    for (int i = 0; i < 4096; i++)
        ST16[i] = (int16_t)rsh64((int64_t)(lg2((uint64_t)(2 * i + 1)) - lg2((uint64_t)(8191 - 2 * i))) * LN2Q16, 24);
    for (int x = 0; x <= SQL; x++) {
        int32_t a = -(int32_t)(((int64_t)x * LOG2EQ16 + 128) >> 8);
        uint64_t e = ex2(a), den = ((uint64_t)1 << 30) + e;
        uint64_t p = (((uint64_t)65536 << 30) + den / 2) / den;
        if (p > 65535) p = 65535;
        SQT[SQL + x] = (uint16_t)p; SQT[SQL - x] = (uint16_t)(x ? 65536 - p : p);
    }
    for (int i = 0; i < 256; i++) RT[i] = (uint16_t)(655360u / (10u * i + 16u));
    for (int c = 0; c < 256; c++) CNT12[c] = (int16_t)((c * 4096 + (c + 2) / 2) / (c + 2));
    for (int k = 0; k <= SSN + 1; k++) INV1[k] = (uint32_t)((((uint64_t)64 << 24) + (64 + k) / 2) / (64 + k));
    LG3 = lg2(3);
}
static inline int32_t inv1(int32_t u) {                    /* u = |z| (Q12) -> 1/(1+|z|), Q24 */
    if (u >= (SSN << 6)) return (int32_t)(((int64_t)1 << 36) / (4096 + u));
    uint32_t k = (uint32_t)u >> 6, f = (uint32_t)u & 63;
    return (int32_t)(INV1[k] - (uint32_t)(((uint64_t)(INV1[k] - INV1[k + 1]) * f) >> 6));
}

/* ==================== model ==================== */
#define NM 12
static const int ORD[NM] = {1, 2, 3, 4, 6, 8, 11, 12, 14, 16, 20, 24};
static int HBH = 22;     /* karma bağlam tabloları 2^HBH kova; 2k <= HBH olan dereceler doğrudan */
static int K2B = 22;     /* k=20 halka dizini: 2^K2B kova x 4 yuva */
static int MTB = 22;     /* eşleşme modeli tablosu: 2^MTB konum */
static int K2S = 1;      /* k=20 dizinine her K2S konumda bir yaz (1 = hepsi) */
#define ML 20            /* eşleşme modeli için en kısa birebir eşleşme */
static int RK = 12, S11 = 16, R1B = 22;   /* tekrar tohumu k, yuva sayısı, karma dizin biti (2k <= R1B ise doğrudan) */
#define S20 4
#define NYE 5            /* yerel bileşim modelleri (v0.9) */
#define NIN0 (NM + 5)    /* modeller + ileri eşleşme + ters eşleşme + sabit + ileri küme + ters küme */
#define NIN (NIN0 + NYE) /* + yerel bileşim girdileri (özellik kapalıyken 0: v0.8 ile aynı sonuç) */
#define RCAP 256
/* tekrar işaretçisi: l = log2(ağırlık) Q16; y = kaçırma ortalaması Q16; isabet oranı önbelleği */
/* tekrar kümesi, alan dizileri (SoA) biçiminde: derleyici işaretçiler üzerinde SIMD yapabilsin.
 * l = log2(ağırlık) Q16; y = kaçırma ortalaması Q16; lqh/lqm/q = isabet oranı önbelleği;
 * v = ex2(l - mc): son normalizasyonda hesaplanan doğrusal ağırlık (en büyük l değişmediyse dağılımda yeniden kullanılır) */
typedef struct {
    int n; int32_t mc;
    int64_t pos[RCAP];
    int32_t l[RCAP], y[RCAP], lqh[RCAP], lqm[RCAP];
    uint32_t q[RCAP], v[RCAP];
    uint16_t nh[RCAP], nt[RCAP];
    uint32_t a3[RCAP], b3[RCAP];                  /* w = 65536 - q: a3 = w / 3, b3 = w % 3 (bölmesiz (1-q)/3 için) */
    uint8_t vok[RCAP], kac[RCAP], s[RCAP];       /* s: işaretçinin bu adımda tahmin ettiği baz */
} Kume;
static int PA4 = 6, PB4 = 2;                  /* q = (4nh + PA4) / (4nt + PA4 + PB4): 1,5 ve 0,5 */
static int REPL = 1, RMAX = 64;
static int32_t RG = 58982, RBETA = 58982, RLIM = 9 << 16, IND_T = 1 << 16, LWINIT = -435412;   /* Q16 */
#define LMIN (-6531176)                         /* log2(1e-30), Q16 */
static int32_t LQH0, LQM0; static uint32_t Q0, A30, B30;
static uint32_t *R11, *R20, *MT;
static Kume KF, KR;
static uint64_t *W2;                              /* paketli dizi, 2 bit/baz (bitboard karşılaştırmaları için) */
static inline uint64_t pakk(int64_t s, int k) {   /* s..s+k-1 bazları (k <= 32), s en düşük bitlerde */
    uint64_t w = (uint64_t)s >> 5; unsigned sh = (unsigned)(s & 31) * 2;
    uint64_t v = (W2[w] >> sh) | ((W2[w + 1] << 1) << (63 - sh));
    return k >= 32 ? v : v & (((uint64_t)1 << (2 * k)) - 1);
}
static inline uint32_t pak8(int64_t s) {          /* s..s+7 bazları, 16 bit, s en düşük bitlerde */
    uint64_t w = (uint64_t)s >> 5; unsigned sh = (unsigned)(s & 31) * 2;
    return (uint32_t)(((W2[w] >> sh) | ((W2[w + 1] << 1) << (63 - sh))) & 0xFFFF);
}
#define NF (KF.n)
#define NR (KR.n)
static int LM[3][2];
static int USE_SSE = 1, USE_INDEL = 1, K2 = 20;
#define AB 33
static int32_t APM1[3 * 256 * 16][AB], APM2[3 * 64 * 16][AB];  /* Q24; x16: rejim sınıfları (OZ_AP1; OZ_APH, OZ_AP2G) */
#define AP3K 7                                                    /* 3. SSE'nin bağlam derecesi (v0.9, OZ_AP3) */
static int32_t APM3[3 << (2 * AP3K)][AB];

typedef struct { uint16_t chk; uint16_t p[3]; uint8_t n[3]; uint8_t pad[5]; } Bucket;
static Bucket *T[NM];
static int direct[NM];
#define NMX 3
#define WS1 (3 * 8 * 4)
#define WS2 (3 * 16)
#define WLIM (1 << 30)                             /* öğrenilen ağırlıklar Q24, |w| <= 64 */
static int32_t W[54 * 4][NIN], W1[WS1 * 4][NIN], W2m[WS2 * 4][NIN], WF[3 * 4][NMX + 1];   /* x4: rejim sınıfı (v0.9) */
static int MX = 3, NLIM = 255;
/* ---- v0.9 modeli: karıştırıcılara "rejim" bilgisi. YER = 1 ve OZ = 0 iken model v0.8 ile birebir aynıdır. ----
 * Yakın geçmişteki hata: kodlanan her bitte |y - p| (Q16) üstel ortalaması, iki pencere (2^-HAR uzun, 2^-HAR2 kısa).
 * Yerel GC: son bazların G/C oranının üstel ortalaması (2^-GCR). İkisi de eşiklerle 4 sınıfa ayrılır ve ağırlık
 * kümesi seçimine eklenir. Yerel bileşim: sabit hızla (2^-YR) uyarlanan 0. (iki hız), 1., 2., 3. derece olasılıkları. */
static int YER = 2;          /* karma tablolarda küme yolu: 1 = tek kova, hep üzerine yaz; 2 = komşu iki kovadan kök sayacı küçük olan atılır */
static int OZ = 511;         /* özellik bitleri: */
#define OZ_YEREL 1           /*   yerel bileşim modelleri (NYE ek girdi) */
#define OZ_HATA 2            /*   2. karıştırıcının kümesi: + uzun pencereli hata sınıfı */
#define OZ_HAT2 4            /*   1. karıştırıcının kümesi: + kısa pencereli hata sınıfı */
#define OZ_GCK 8             /*   3. karıştırıcının kümesi: + yerel GC sınıfı */
#define OZ_WFH 16            /*   son katman karıştırıcısının kümesi: + uzun pencereli hata sınıfı */
#define OZ_APH 32            /*   2. SSE bağlamı: + uzun pencereli hata sınıfı */
#define OZ_AP1 64            /*   1. SSE bağlamı: + kısa pencereli hata sınıfı ve yerel GC sınıfı */
#define OZ_AP2G 128          /*   2. SSE bağlamı: + yerel GC sınıfı */
#define OZ_AP3 256           /*   3. SSE: son AP3K bazın bağlamıyla; son olasılık (pm + 2a1 + 2a2 + 2a3) / 7 */
#define OZ_HEPSI 511
static int YR[NYE] = {4, 6, 4, 4, 5};
static int HAR = 6, HAR2 = 3, GCR = 5;
static int HAE[3] = {9830, 19660, 26214}, HAE2[3] = {9830, 19660, 26214}, GCE[3] = {21627, 27525, 34079};   /* sınıf eşikleri, Q16: 0,15 0,30 0,40 | 0,33 0,42 0,52 */
static uint16_t YL0a[3], YL0b[3], YL1[4][3], YL2[16][3], YL3[64][3];
static int32_t LR = 67109, LR2 = 33554;          /* 0,004 ve 0,002, Q24 */
/* gizli katmanlı düzeltici ağ (karıştırıcının logitine artık ekler) */
#define NNI 40
#define NHM 128
static int NN = 1, NH = 32;
static int32_t NLR = 201327;                     /* 0,012, Q24 */
static int32_t WH[NHM][NNI], VH[NHM + 1];
static uint32_t rng_s = 12345u;
static uint16_t MPF[16][3], MPR[16][3];
static int child[3][2], plen[4], pnode[4][3], pbit[4][3];
static const char *BS = "ACGT";
static int SESSIZ = 0;
static uint64_t AYRILAN = 0;

static int code(char c) { const char *q = c ? strchr(BS, c) : NULL; return q ? (int)(q - BS) : -1; }

static double simdi(void) {
#if defined(CLOCK_MONOTONIC) && !defined(_WIN32)
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9;
#else
    return (double)clock() / CLOCKS_PER_SEC;
#endif
}

static long tepe_kb(void) {                      /* Linux: süreç tepe bellek (VmHWM, kB) */
    FILE *f = fopen("/proc/self/status", "r"); char s[256]; long v = -1;
    if (!f) return -1;
    while (fgets(s, sizeof s, f)) if (!strncmp(s, "VmHWM:", 6)) { v = atol(s + 6); break; }
    fclose(f); return v;
}

static void *buyuk(uint64_t sz) {                /* büyük tablolar: 2 MB hizalı, büyük sayfa önerisi, sıfırlı */
    void *p = NULL;
    if (sz > (uint64_t)SIZE_MAX / 2) { fprintf(stderr, "bellek yok (%.2f GB istendi)\n", sz / 1e9); exit(1); }
#ifndef _WIN32
    if (sz >= ((uint64_t)1 << 21)) {
        if (posix_memalign(&p, (size_t)1 << 21, (size_t)sz)) p = NULL;
#ifdef MADV_HUGEPAGE
        if (p) madvise(p, (size_t)sz, MADV_HUGEPAGE);
#endif
        if (p) memset(p, 0, (size_t)sz);
    } else
#endif
    p = calloc(1, sz ? (size_t)sz : 1);
    if (!p) { fprintf(stderr, "bellek yok (%.2f GB istendi)\n", sz / 1e9); exit(1); }
    AYRILAN += sz;
    return p;
}

static int findp(int node, int sym, int d) {
    if (d >= 3) return 0;                          /* ağaç en çok 3 düzey */
    for (int y = 0; y < 2; y++) {
        int c = child[node][y];
        pnode[sym][d] = node; pbit[sym][d] = y;
        if (c == -(sym + 1)) { plen[sym] = d + 1; return 1; }
        if (c >= 0 && findp(c, sym, d + 1)) return 1;
    }
    return 0;
}

static int leafmask(int c) { return c < 0 ? 1 << (-c - 1) : leafmask(child[c][0]) | leafmask(child[c][1]); }

static int build_tree(const char *spec) {           /* 0: hatalı */
    int s[4];
    const char *q = strchr(spec, ':');
    if (!q || strlen(q + 1) != 4) return 0;
    for (int i = 0; i < 4; i++) { s[i] = code(q[1 + i]); if (s[i] < 0) return 0; }
    for (int i = 0; i < 4; i++) for (int j = 0; j < i; j++) if (s[i] == s[j]) return 0;
    if (!strncmp(spec, "zincir:", 7)) {           /* X? -> Y? -> Z/W */
        child[0][1] = -(s[0] + 1); child[0][0] = 1;
        child[1][1] = -(s[1] + 1); child[1][0] = 2;
        child[2][1] = -(s[2] + 1); child[2][0] = -(s[3] + 1);
    } else if (!strncmp(spec, "cift:", 5)) {      /* {X,Y} | {Z,W} */
        child[0][1] = 1; child[0][0] = 2;
        child[1][1] = -(s[0] + 1); child[1][0] = -(s[1] + 1);
        child[2][1] = -(s[2] + 1); child[2][0] = -(s[3] + 1);
    } else return 0;
    for (int sym = 0; sym < 4; sym++) if (!findp(0, sym, 0)) return 0;
    for (int nd = 0; nd < 3; nd++) for (int y = 0; y < 2; y++) LM[nd][y] = leafmask(child[nd][y]);
    return 1;
}

/* ---- bellek planı ---- */
static uint64_t tablo_bayt(int hbh) {
    uint64_t s = 0;
    for (int m = 0; m < NM; m++) { int k = ORD[m]; s += ((2 * k <= hbh) ? (1ULL << (2 * k)) : (1ULL << hbh)) * sizeof(Bucket); }
    return s;
}
#define EK_BAYT (32ULL << 20)   /* karıştırıcı, SSE, G/Ç tamponları, kod, yığın */
static uint64_t plan_bayt(uint64_t n, int rm, int hbh, int k2b, int mtb, int r1b) {
    uint64_t s = n + ((n >> 5) + 2) * 8 + tablo_bayt(hbh) + (4ULL << mtb) + EK_BAYT;   /* dizi (1 bayt/baz) + paketli kopya W2 (2 bit/baz) */
    if (rm) s += ((uint64_t)S11 * 4 << (2 * RK <= r1b ? 2 * RK : r1b)) + (K2 ? ((uint64_t)S20 * 4 << k2b) : 0);
    return s;
}
static void butce(uint64_t n, int rm, uint64_t B) {   /* bütçeye sığan en büyük boyutlar: sırayla birer artır */
    /* R1B (k=12 dizini) büyütülmez: chr21'de 22 -> 24 bit 1.144 bayt kötü ve +768 MB (v0.10.1'de ölçüldü) */
    int v[3] = {22, 22, 22}, cap[3], lg = 0;
    while (lg < 40 && (1ULL << lg) < n) lg++;
    cap[0] = lg + 1; cap[1] = lg - 1; cap[2] = lg + 1;
    for (int j = 0; j < 3; j++) { if (cap[j] > 32) cap[j] = 32; if (cap[j] < 22) cap[j] = 22; }
    if (plan_bayt(n, rm, 22, 22, 22, R1B) > B) {
        fprintf(stderr, "butce yetmez: en az %.2f GB gerekli\n", plan_bayt(n, rm, 22, 22, 22, R1B) / 1e9); exit(1);
    }
    for (int ilerle = 1; ilerle;) {
        ilerle = 0;
        for (int j = 0; j < 3; j++) {
            if (v[j] >= cap[j]) continue;
            v[j]++;
            if (plan_bayt(n, rm, v[0], v[1], v[2], R1B) <= B) ilerle = 1; else v[j]--;
        }
    }
    HBH = v[0]; K2B = v[1]; MTB = v[2];
}

#define LQT 1024
static int32_t LGA[LQT], LGD[LQT], LGM[LQT];     /* lg2(4k+PA4), lg2(4k+PA4+PB4), lg2(4k+PB4)-lg2(3): sayaç tabloları */
static void lq_init(void) {
    for (unsigned k = 0; k < LQT; k++) {
        LGA[k] = lg2(4u * k + (unsigned)PA4); LGD[k] = lg2(4u * k + (unsigned)(PA4 + PB4)); LGM[k] = lg2(4u * k + (unsigned)PB4) - LG3;
    }
}
static inline void kq(Kume *K, int r) {             /* isabet oranı q ve log2 q, log2((1-q)/3); seyrek yol (nt >= LQT) */
    unsigned nt = K->nt[r], nh = K->nh[r], nm = nt - nh;
    int32_t ld = nt < LQT ? LGD[nt] : lg2(4u * nt + (unsigned)(PA4 + PB4));
    K->lqh[r] = (nh < LQT ? LGA[nh] : lg2(4u * nh + (unsigned)PA4)) - ld;
    K->lqm[r] = (nm < LQT ? LGM[nm] : lg2(4u * nm + (unsigned)PB4) - LG3) - ld;
    K->q[r] = ex2(K->lqh[r]) >> 14;
    uint32_t w = 65536 - K->q[r]; K->a3[r] = bol3(w); K->b3[r] = w - 3 * K->a3[r];
}

static void init(int rm) {
    tablo_init();
    for (int m = 0; m < NM; m++) {
        int k = ORD[m];
        direct[m] = (2 * k <= HBH);
        uint64_t sz = direct[m] ? ((uint64_t)1 << (2 * k)) : ((uint64_t)1 << HBH);
        T[m] = (Bucket *)buyuk(sz * sizeof(Bucket));
        for (uint64_t i = 0; i < sz; i++) T[m][i].p[0] = T[m][i].p[1] = T[m][i].p[2] = 32768;
    }
    for (int w = 0; w < 54 * 4; w++) for (int i = 0; i < NIN; i++) W[w][i] = 2516582;      /* 0,15 */
    for (int w = 0; w < WS1 * 4; w++) for (int i = 0; i < NIN; i++) W1[w][i] = 2516582;
    for (int w = 0; w < WS2 * 4; w++) for (int i = 0; i < NIN; i++) W2m[w][i] = 2516582;
    rng_s = 12345u;
    for (int j = 0; j < NHM; j++) {                 /* (U[0,1) - 0,5) * 0,3, Q24 */
        for (int i = 0; i < NNI; i++) {
            rng_s = rng_s * 1664525u + 1013904223u;
            WH[j][i] = (int32_t)(((int64_t)(rng_s >> 8) - 8388608) * 3 / 10);
        }
        VH[j] = 0;
    }
    VH[NHM] = 0;
    for (int w = 0; w < 3 * 4; w++) { for (int i = 0; i <= NMX; i++) WF[w][i] = i == 0 ? (1 << 24) : 0; }
    for (int j = 0; j < AB; j++) {
        int32_t v = sq((j - 16) * 128) << 8;
        for (int c = 0; c < 3 * 256 * 16; c++) APM1[c][j] = v;
        for (int c = 0; c < 3 * 64 * 16; c++) APM2[c][j] = v;
        if (OZ & OZ_AP3) for (int c = 0; c < (3 << (2 * AP3K)); c++) APM3[c][j] = v;
    }
    for (int nd = 0; nd < 3; nd++) {
        YL0a[nd] = YL0b[nd] = 32768;
        for (int c = 0; c < 4; c++) YL1[c][nd] = 32768;
        for (int c = 0; c < 16; c++) YL2[c][nd] = 32768;
        for (int c = 0; c < 64; c++) YL3[c][nd] = 32768;
    }
    for (int i = 0; i < 16; i++) for (int j = 0; j < 3; j++) MPF[i][j] = MPR[i][j] = 49152;
    lq_init();
    { static Kume k0; memset(&k0, 0, sizeof k0); kq(&k0, 0); LQH0 = k0.lqh[0]; LQM0 = k0.lqm[0]; Q0 = k0.q[0]; A30 = k0.a3[0]; B30 = k0.b3[0]; }
    MT = (uint32_t *)buyuk((uint64_t)4 << MTB);
    if (rm) {
        R11 = (uint32_t *)buyuk((uint64_t)S11 * 4 << (2 * RK <= R1B ? 2 * RK : R1B));
        if (K2) R20 = (uint32_t *)buyuk((uint64_t)S20 * 4 << K2B);
    }
}

static void temizle(uint8_t *seq) {                /* bütün büyük tabloları bırak (sızıntı denetimi temiz kalsın) */
    for (int m = 0; m < NM; m++) { free(T[m]); T[m] = NULL; }
    free(MT); free(R11); free(R20); MT = R11 = R20 = NULL;
    free(seq);
}

static inline uint64_t hsh(uint64_t c, int k) {
    uint64_t h = (c + 1) * 0x9E3779B97F4A7C15ULL ^ ((uint64_t)k * 0xD6E8FEB86659FD93ULL);
    h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 32;
    return h;
}


/* kova: karma bir kez hesaplanır (önceden getirme için erken), kova sonra alınır; bucket() ile aynı sonuç */
#if defined(__GNUC__) || defined(__clang__)
#define ONAL(p) __builtin_prefetch((const void *)(p), 1, 3)
#else
#define ONAL(p) ((void)0)
#endif
static inline uint64_t kova_karma(int m, uint64_t ctx) { return direct[m] ? ctx : hsh(ctx, ORD[m]); }
static inline Bucket *kova_adres(int m, uint64_t kh) { return direct[m] ? &T[m][kh] : &T[m][kh >> (64 - HBH)]; }
static inline Bucket *kova_al(int m, uint64_t kh) {
    if (direct[m]) return &T[m][kh];
    Bucket *b = &T[m][kh >> (64 - HBH)];
    uint16_t chk = (uint16_t)((kh >> 8) | 1);
    if (YER == 2) {                                 /* iki kovalık küme (aynı önbellek satırı): eşleşen yoksa az görülmüş olan atılır */
        Bucket *g = &T[m][(kh >> (64 - HBH)) & ~(uint64_t)1];
        const int e1 = g[1].chk == chk;             /* chk hep tek sayı, boş kova 0: ikisi birden eşleşemez */
        if ((g[0].chk == chk) | e1) return g + e1;
        b = g + (g[1].n[0] < g[0].n[0]);
    } else if (b->chk == chk) return b;
    b->chk = chk; b->p[0] = b->p[1] = b->p[2] = 32768; b->n[0] = b->n[1] = b->n[2] = 0;
    return b;
}
static inline void upd(Bucket *b, int node, int y) {
    int n = b->n[node];
    int p = b->p[node];
    int target = y ? 65535 : 0;
    p += (int)asr64((int64_t)(target - p) * RT[n], 16);
    if (p < 32) p = 32;
    if (p > 65503) p = 65503;
    b->p[node] = (uint16_t)p;
    if (n < NLIM) b->n[node] = (uint8_t)(n + 1);
}
static inline void updm(uint16_t *p, int ok) { int v = *p; v += ok ? (65535 - v) >> 5 : -(v >> 5); *p = (uint16_t)v; }

static inline int32_t dot_q8(const int32_t *w, const int32_t *x, int n) {   /* Q24 x Q8 -> Q8 */
    int64_t s = 0;
    for (int j = 0; j < n; j++) s += (int64_t)w[j] * x[j];
    return (int32_t)rsh64(s, 24);
}
static inline void train(int32_t *w, const int32_t *x, int n, int32_t err, int32_t lr) {   /* err Q16 */
    for (int j = 0; j < n; j++) w[j] = sat32(w[j] + rsh64((int64_t)err * x[j] * lr, 24), WLIM);
}

/* karıştırıcı girdileri: yerel bileşim kapalıyken son NYE girdi hep 0; o zaman kısa döngü (aynı sonuç, v0.8 hızı) */
static inline int32_t dot_g(const int32_t *w, const int32_t *x, int tam) { return tam ? dot_q8(w, x, NIN) : dot_q8(w, x, NIN0); }
static inline void train_g(int32_t *w, const int32_t *x, int tam, int32_t err, int32_t lr) {
    if (tam) train(w, x, NIN, err, lr); else train(w, x, NIN0, err, lr);
}

/* ---- bayt tamponu ve değişken uzunluklu tamsayı (LEB128) ---- */
typedef struct { uint8_t *b; size_t n, cap; } Tampon;
static void tb_bayt(Tampon *t, int c) {
    if (t->n == t->cap) {
        size_t yc = t->cap ? t->cap * 2 : 4096;
        uint8_t *y = (uint8_t *)realloc(t->b, yc);
        if (!y) { fprintf(stderr, "bellek yok\n"); exit(1); }
        t->b = y; t->cap = yc;
    }
    t->b[t->n++] = (uint8_t)c;
}
static void tb_vu(Tampon *t, uint64_t v) { while (v >= 128) { tb_bayt(t, (int)(v & 127) | 128); v >>= 7; } tb_bayt(t, (int)v); }
static void tb_ekle(Tampon *t, const uint8_t *p, size_t k) { for (size_t i = 0; i < k; i++) tb_bayt(t, p[i]); }
static void tb_bosalt(Tampon *t) { free(t->b); t->b = NULL; t->n = t->cap = 0; }
typedef struct { const uint8_t *b; size_t n, i; int hata; } Okur;   /* sınır denetimli okuyucu */
static uint64_t ok_vu(Okur *o) {
    uint64_t v = 0;
    for (int s = 0; ; s += 7) {
        if (o->i >= o->n || s > 63) { o->hata = 1; return 0; }
        int c = o->b[o->i++];
        if (s == 63 && (c & 126)) { o->hata = 1; return 0; }
        v |= (uint64_t)(c & 127) << s;
        if (!(c & 128)) return v;
    }
}
static int ok_bayt(Okur *o) { if (o->i >= o->n) { o->hata = 1; return 0; } return o->b[o->i++]; }

/* ---- aritmetik kodlayıcı (32 bit, taşmasız); çıkış bir tampona ya da dosyaya, giriş bir tampondan ya da dosyadan ---- */
static uint32_t x1, x2, xx;
static FILE *fo, *fi;
static Tampon *OB;                               /* NULL ise fo'ya yazılır */
static const uint8_t *IB; static size_t IL, IP; /* NULL ise fi'den okunur; sondan sonrası 0 */
static inline void cik_bayt(int c) { if (OB) tb_bayt(OB, c); else putc(c, fo); }
static inline int gir_bayt(void) {
    if (IB) return IP < IL ? IB[IP++] : 0;
    int c = getc(fi); return c == EOF ? 0 : c;
}
static void enc(int y, int p16) {
    uint32_t xm = x1 + (uint32_t)(((uint64_t)(x2 - x1) * (uint32_t)p16) >> 16);
    if (y) x2 = xm; else x1 = xm + 1;
    while (((x1 ^ x2) & 0xff000000u) == 0) { cik_bayt((int)(x2 >> 24)); x1 <<= 8; x2 = (x2 << 8) | 255; }
}
static int dec(int p16) {
    uint32_t xm = x1 + (uint32_t)(((uint64_t)(x2 - x1) * (uint32_t)p16) >> 16);
    int y = xx <= xm;
    if (y) x2 = xm; else x1 = xm + 1;
    while (((x1 ^ x2) & 0xff000000u) == 0) { x1 <<= 8; x2 = (x2 << 8) | 255; xx = (xx << 8) | (uint32_t)gir_bayt(); }
    return y;
}
static void kod_bas(void) { x1 = 0; x2 = 0xffffffffu; }
/* bitiş: [x1, x2] içinde, ardı sıfırlarla dolan en kısa değeri yaz (en çok 1 bayt; açıcı eksik baytları 0 okur) */
static void kod_bitir(void) {
    for (int k = 0; k <= 4; k++) {
        uint64_t birim = (uint64_t)1 << (32 - 8 * k), v = ((uint64_t)x1 + birim - 1) / birim * birim;
        if (v <= x2) { for (int j = 0; j < k; j++) cik_bayt((int)(v >> (24 - 8 * j)) & 255); return; }
    }
}
static void ac_bas(void) { x1 = 0; x2 = 0xffffffffu; xx = 0; for (int i = 0; i < 4; i++) xx = (xx << 8) | (uint32_t)gir_bayt(); }

static inline int has_pos(const Kume *K, int64_t pos) {   /* dallanmasız tarama (SIMD'ye uygun) */
    int f = 0;
    for (int r = 0; r < K->n; r++) f |= K->pos[r] == pos;
    return f;
}
/* yeni işaretçi: yer varsa ekle; doluysa (REPL) ağırlığı WINIT'ten küçük en zayıfın yerine koy */
static inline void ekle(Kume *K, int64_t pos, int fwd, const uint8_t *seq) {
    if (has_pos(K, pos)) return;
    int r = K->n;
    if (r >= RMAX) {
        if (!REPL) return;
        int b = 0; for (int t = 1; t < K->n; t++) if (K->l[t] < K->l[b]) b = t;
        if (K->l[b] >= LWINIT) return;
        r = b;
    } else K->n++;
    K->pos[r] = pos; K->l[r] = LWINIT; K->y[r] = 0; K->nh[r] = K->nt[r] = 0;
    K->lqh[r] = LQH0; K->lqm[r] = LQM0; K->q[r] = Q0; K->a3[r] = A30; K->b3[r] = B30; K->vok[r] = 0;
    K->s[r] = (uint8_t)(fwd ? seq[pos] : 3 - seq[pos]);
}

/* kümenin 4 baz üzerindeki (ölçeksiz) dağılımı: her işaretçi kendi tahminine q, diğerlerine (1-q)/3 verir.
 * D[t] = (bütün o'ların toplamı) - (t'yi tahmin edenlerin o'ları) + (t'yi tahmin edenlerin own'ları): dağınık yazma yok.
 * o = taban(v (65536-q) / 3) = v a3 + taban(v b3 / 3) (w = 3 a3 + b3): bölme yok. Sonuç eski kodla aynı. */
static int set_dist(Kume *K, uint64_t *D, int32_t *mx) {
    const int n = K->n;
    if (n == 0) return 0;
    int32_t m = K->l[0];
    for (int r = 1; r < n; r++) m = K->l[r] > m ? K->l[r] : m;
    const int onb = m == K->mc;                    /* en büyük l değişmedi: önbellekteki v aynı tamsayı */
    uint64_t W0 = 0, W1 = 0, W2_ = 0, W3 = 0, O0 = 0, O1 = 0, O2 = 0, O3 = 0, Y0 = 0, Y1 = 0, Y2 = 0, Y3 = 0, OT = 0;
    uint32_t *restrict kv = K->v; const uint8_t *restrict kvok = K->vok, *restrict ks = K->s;
    const int32_t *restrict kl = K->l; const uint32_t *restrict kqq = K->q, *restrict ka3 = K->a3, *restrict kb3 = K->b3;
    const uint32_t *restrict e2 = EX2T;
    if (!onb) for (int r = 0; r < n; r++) {          /* önbellek geçersiz: hepsini yeniden hesapla */
        int32_t a = kl[r] - m; a = a > 0 ? 0 : a; uint32_t sf = a <= -(31 << 16); int32_t bb = sf ? 0 : a, ip = bb >> 16;
        uint32_t f = (uint32_t)(bb - ip * 65536), ei = f >> 6, er = f & 63;
        uint32_t ev = e2[ei] + (((e2[ei + 1] - e2[ei]) * er) >> 6);
        kv[r] = sf ? 0 : ev >> (uint32_t)(-ip);
    } else for (int r = 0; r < n; r++) if (!kvok[r]) kv[r] = ex2v(kl[r] - m);   /* yalnız yeni işaretçiler */
    for (int r = 0; r < n; r++) {
        uint32_t v = kv[r];                                   /* Q30, en büyüğü 2^30 */
        uint64_t own = (uint64_t)v * kqq[r], o = (uint64_t)v * ka3[r] + (((uint64_t)(v * kb3[r]) * 0xAAAAAAABu) >> 33);
        int s = ks[r];
        OT += o;
        W0 += s == 0 ? v : 0; W1 += s == 1 ? v : 0; W2_ += s == 2 ? v : 0; W3 += s == 3 ? v : 0;
        O0 += s == 0 ? o : 0; O1 += s == 1 ? o : 0; O2 += s == 2 ? o : 0; O3 += s == 3 ? o : 0;
        Y0 += s == 0 ? own : 0; Y1 += s == 1 ? own : 0; Y2 += s == 2 ? own : 0; Y3 += s == 3 ? own : 0;
    }
    D[0] = OT - O0 + Y0; D[1] = OT - O1 + Y1; D[2] = OT - O2 + Y2; D[3] = OT - O3 + Y3;
    uint64_t tot = W0 + W1 + W2_ + W3, wm = W0;
    wm = W1 > wm ? W1 : wm; wm = W2_ > wm ? W2_ : wm; wm = W3 > wm ? W3 : wm;
    *mx = (int32_t)((wm << 16) / tot);                          /* Q16 */
    return 1;
}
#define SIL 2358                                                 /* ln(9999), Q8: p 1e-4 .. 1-1e-4 */
static inline int32_t set_in(const uint64_t *D, int node) {
    uint64_t a = 0, b = 0;
    for (int s = 0; s < 4; s++) { if (LM[node][1] >> s & 1) a += D[s]; else if (LM[node][0] >> s & 1) b += D[s]; }
    if (!a) return -SIL;
    if (!b) return SIL;
    int32_t v = (int32_t)rsh64((int64_t)(lg2(a) - lg2(b)) * LN2Q16, 24);
    return v > SIL ? SIL : v < -SIL ? -SIL : v;
}
/* kaçıran işaretçi için ±1, ±2 kaydırılmış hizaları dene: son 8 baz tutuyorsa oraya geç (indel).
 * 8 bazlık karşılaştırma tek 16 bitlik karşılaştırma (paketli dizi): ileri için q-8..q-1 = i-7..i (son8),
 * ters için q+1..q+8 = tümleyen(i, i-1, .., i-7) (tson8). Sonuç eski bayt bayt döngüyle aynı. */
static int try_shift(Kume *K, int r, int fwd, int64_t i, uint32_t son8, uint32_t tson8) {
    static const int SH[4] = {1, -1, 2, -2};
    for (int a = 0; a < 4; a++) {
        int64_t q = K->pos[r] + SH[a];
        if (fwd) { if (q - 8 < 0 || q > i || pak8(q - 8) != son8) continue; }
        else     { if (q < 0 || q + 8 > i || pak8(q + 1) != tson8) continue; }
        if (!has_pos(K, q)) { K->pos[r] = q; K->y[r] = 0; return 1; }
    }
    return 0;
}
/* kodlanan baz x'e göre ağırlıkları güncelle (log2 alanında: l <- RG*l + log2 q), normalize et, ilerlet, kötüleşeni bırak.
 * 64 bitlik çarpım-kaydırmalar 32 bitte (eşit): RG*l = RG*lh*2^16 + RG*ll, ll = l mod 2^16 (0..65535). */
static void set_upd(Kume *K, int fwd, const uint8_t *seq, int x, int64_t i, uint32_t son8, uint32_t tson8) {
    const int n = K->n;
    if (!n) return;
    int32_t m = INT32_MIN;
    int seyrek = 0;
    ZBAS();
    const uint32_t rg = (uint32_t)RG, rb = (uint32_t)RBETA;
    {   /* SIMD'ye uygun: dallanma yok, tablolar dizinle; restrict: diziler birbiriyle ve tablolarla örtüşmez */
        const uint8_t *restrict ks = K->s; uint8_t *restrict kac = K->kac;
        int32_t *restrict kl = K->l, *restrict ky = K->y, *restrict klqh = K->lqh, *restrict klqm = K->lqm;
        uint16_t *restrict knt = K->nt, *restrict knh = K->nh;
        uint32_t *restrict kqq = K->q, *restrict ka3 = K->a3, *restrict kb3 = K->b3;
        const int32_t *restrict lga = LGA, *restrict lgd = LGD, *restrict lgm = LGM;
        const uint32_t *restrict e2 = EX2T;
        for (int r = 0; r < n; r++) {
            int hit = ks[r] == x;
            kac[r] = (uint8_t)!hit;
            int32_t l = kl[r], lh = l >> 16; uint32_t ll = (uint32_t)(l - lh * 65536);
            l = (int32_t)rg * lh + (int32_t)((rg * ll + 32768u) >> 16) + (hit ? klqh[r] : klqm[r]);
            kl[r] = l;
            int32_t y = ky[r], yh = y >> 16; uint32_t yl = (uint32_t)(y - yh * 65536);
            ky[r] = (int32_t)rb * yh + (int32_t)((rb * yl + 32768u) >> 16) + (hit ? 0 : 65536);
            uint32_t nt = knt[r], nh = knh[r];
            uint32_t yari = nt == 65535;
            nt = (yari ? nt >> 1 : nt) + 1; nh = (yari ? nh >> 1 : nh) + (uint32_t)hit;
            knt[r] = (uint16_t)nt; knh[r] = (uint16_t)nh;
            seyrek |= nt >= LQT;
            uint32_t ntc = nt < LQT ? nt : LQT - 1, nhc = nh < LQT ? nh : LQT - 1, nmc = nt - nh < LQT ? nt - nh : LQT - 1;
            int32_t ld = lgd[ntc], lqh = lga[nhc] - ld;
            klqh[r] = lqh; klqm[r] = lgm[nmc] - ld;
            /* ex2v satır içi (aynı formül) */
            int32_t a = lqh > 0 ? 0 : lqh; uint32_t sf = a <= -(31 << 16); int32_t bb = sf ? 0 : a, ip = bb >> 16;
            uint32_t f = (uint32_t)(bb - ip * 65536), ei = f >> 6, er = f & 63;
            uint32_t ev = e2[ei] + (((e2[ei + 1] - e2[ei]) * er) >> 6);
            uint32_t q = (sf ? 0 : ev >> (uint32_t)(-ip)) >> 14, w = 65536 - q, a3 = (uint32_t)(((uint64_t)w * 0xAAAAAAABu) >> 33);
            kqq[r] = q; ka3[r] = a3; kb3[r] = w - 3 * a3;
            m = l > m ? l : m;
        }
    }
    if (seyrek) for (int r = 0; r < n; r++) if (K->nt[r] >= LQT) kq(K, r);   /* çok yaşlı işaretçiler: tam hesap */
    ZBIT(0);
    uint64_t S = 0;
    {
        const int32_t *restrict kl = K->l; uint32_t *restrict kv = K->v; const uint32_t *restrict e2 = EX2T;
        for (int r = 0; r < n; r++) {
            int32_t a = kl[r] - m; a = a > 0 ? 0 : a; uint32_t sf = a <= -(31 << 16); int32_t bb = sf ? 0 : a, ip = bb >> 16;
            uint32_t f = (uint32_t)(bb - ip * 65536), ei = f >> 6, er = f & 63;
            uint32_t ev = e2[ei] + (((e2[ei + 1] - e2[ei]) * er) >> 6), v = sf ? 0 : ev >> (uint32_t)(-ip);
            kv[r] = v; S += v;
        }
    }
    int32_t L = m + lg2(S) - (30 << 16);
    K->mc = m - L;
    ZBIT(1);
    int k = 0;
    const int64_t adim = fwd ? 1 : -1;
    for (int r = 0; r < n; r++) {
        K->l[r] -= L;
        K->pos[r] += adim;
        if (USE_INDEL && K->y[r] > IND_T && K->pos[r] >= 0 && K->kac[r]) try_shift(K, r, fwd, i, son8, tson8);
        if (K->y[r] <= RLIM && K->pos[r] >= 0 && K->l[r] > LMIN) {
            if (k != r) {
                K->pos[k] = K->pos[r]; K->l[k] = K->l[r]; K->y[k] = K->y[r]; K->lqh[k] = K->lqh[r]; K->lqm[k] = K->lqm[r];
                K->q[k] = K->q[r]; K->a3[k] = K->a3[r]; K->b3[k] = K->b3[r]; K->v[k] = K->v[r]; K->nh[k] = K->nh[r]; K->nt[k] = K->nt[r];
            }
            K->vok[k] = 1;
            K->s[k] = (uint8_t)(fwd ? seq[K->pos[k]] : 3 - seq[K->pos[k]]);
            k++;
        }
    }
    K->n = k;
    ZBIT(2);
}

static double T0;
static void ilerleme(uint64_t i, uint64_t n, const char *ne) {
    if (SESSIZ) return;
    double t = simdi() - T0, hiz = i / (t > 0 ? t : 1e-9);
    fprintf(stderr, "%s %5.1f%%  %.1f/%.1f M baz  %.2f M baz/s  gecen %.1f dk  kalan ~%.1f dk%s",
            ne, 100.0 * i / n, i / 1e6, n / 1e6, hiz / 1e6, t / 60, (n - i) / hiz / 60, isatty(2) ? "   \r" : "\n");
}

static void run(int mode, uint8_t *seq, uint64_t n, int ir, int rm) {
    W2 = (uint64_t *)buyuk(((n >> 5) + 2) * 8);
    uint64_t h = 0, rc = 0;
    int64_t fptr = 0, rptr = 0; int flen = 0, rlen = 0;
    const uint64_t mML = ((uint64_t)1 << (2 * ML)) - 1;
    Bucket *bk[NM];
    int32_t in[NIN], in2[NMX + 1], xn[NNI], hh[NHM], hi2[NHM], xmax = 0;
    const int oz_yerel = OZ & OZ_YEREL, oz_hata = OZ & OZ_HATA, oz_hat2 = OZ & OZ_HAT2, oz_gck = OZ & OZ_GCK,
              oz_wfh = OZ & OZ_WFH, oz_aph = OZ & OZ_APH, oz_ap1 = OZ & OZ_AP1, oz_ap2g = OZ & OZ_AP2G, oz_ap3 = OZ & OZ_AP3,
              oz_hat = OZ & (OZ_HATA | OZ_HAT2 | OZ_WFH | OZ_APH | OZ_AP1), oz_gc = OZ & (OZ_GCK | OZ_AP1 | OZ_AP2G);
    int32_t ehat = 26214, ehk = 26214, gcw = 26870;     /* hata ortalamaları (0,4) ve GC oranı (0,41), Q16 */
    for (int k = 0; k < NYE; k++) in[NIN0 + k] = 0;
    uint64_t kh[NM], irh[NM];
    for (int m = 0; m < NM; m++) kh[m] = kova_karma(m, 0);
    uint64_t adim = n / 1000 + 1, sonraki = adim;     /* binde bir: büyük dizide izleyici dakikada birkaç satır görür */
    KF.n = KR.n = 0; KF.mc = KR.mc = INT32_MIN;
    for (uint64_t i = 0; i < n; i++) {
        if (i == sonraki) { ilerleme(i, n, mode ? "acma" : "sikistirma"); sonraki += adim; }
        uint64_t DF[4], DR[4]; int32_t mxf = 0, mxr = 0;
        ZBAS();
        int af = rm ? set_dist(&KF, DF, &mxf) : 0;
        int ar = rm ? set_dist(&KR, DR, &mxr) : 0;
        int32_t nf12 = NF * 4096 / RMAX, nr12 = NR * 4096 / RMAX;
        ZBIT(3);
        for (int m = 0; m < NM; m++) bk[m] = kova_al(m, kh[m]);
        int psf = flen ? seq[fptr] : -1;
        int psr = rlen ? 3 - seq[rptr] : -1;
        int okf = psf >= 0, okr = psr >= 0;
        int lbf = flen ? ((flen - ML) >> 3) : 0; if (lbf > 15) lbf = 15;
        int lbr = rlen ? ((rlen - ML) >> 3) : 0; if (lbr > 15) lbr = 15;
        int node = 0, d = 0, sym = mode == 0 ? seq[i] : -1;
        const int hl4 = ehat < HAE[0] ? 0 : ehat < HAE[1] ? 1 : ehat < HAE[2] ? 2 : 3;      /* uzun pencereli hata sınıfı */
        const int hk4 = ehk < HAE2[0] ? 0 : ehk < HAE2[1] ? 1 : ehk < HAE2[2] ? 2 : 3;     /* kısa pencereli hata sınıfı */
        const int gcq = gcw < GCE[0] ? 0 : gcw < GCE[1] ? 1 : gcw < GCE[2] ? 2 : 3;        /* yerel GC sınıfı */
        const unsigned yc1 = (unsigned)(h & 3), yc2 = (unsigned)(h & 15), yc3 = (unsigned)(h & 63);
        ZBIT(4);
        for (;;) {
            for (int m = 0; m < NM; m++) in[m] = ST16[bk[m]->p[node] >> 4];
            int ebf = okf ? pbit[psf][d] : 0, ebr = okr ? pbit[psr][d] : 0;
            in[NM] = okf ? (ebf ? 1 : -1) * ST16[MPF[lbf][node] >> 4] : 0;
            in[NM + 1] = okr ? (ebr ? 1 : -1) * ST16[MPR[lbr][node] >> 4] : 0;
            in[NM + 2] = 64;                                                    /* 0,25 */
            in[NM + 3] = af ? set_in(DF, node) : 0;
            in[NM + 4] = ar ? set_in(DR, node) : 0;
            uint16_t *yp[NYE] = {&YL0a[node], &YL0b[node], &YL1[yc1][node], &YL2[yc2][node], &YL3[yc3][node]};
            if (oz_yerel) for (int k = 0; k < NYE; k++) in[NIN0 + k] = YR[k] ? ST16[*yp[k] >> 4] : 0;
            int ws = ((node * 3 + (okf ? (flen < 32 ? 1 : 2) : 0)) * 2 + okr) * 3 + (af ? (mxf > 49152 ? 2 : 1) : 0);
            if (oz_hat2) ws = ws * 4 + hk4;
            const int wfi = oz_wfh ? node * 4 + hl4 : node;
            int32_t dk[NMX] = {0, 0, 0}, pk[NMX] = {0, 0, 0}; int wk[NMX] = {ws, 0, 0};
            dk[0] = dot_g(W[ws], in, oz_yerel); pk[0] = sq(dk[0]);
            int32_t dot = dk[0];
            if (MX > 1) {
                int hi = 0;
                for (int m = NM - 1; m >= 0; m--) if (bk[m]->n[node]) { hi = m; break; }
                int nn = bk[hi]->n[node];
                int ci = hi < 5 ? 0 : hi - 4, nb = nn <= 1 ? 0 : nn == 2 ? 1 : nn <= 5 ? 2 : 3;
                wk[1] = (node * 8 + ci) * 4 + nb;
                if (oz_hata) wk[1] = wk[1] * 4 + hl4;
                dk[1] = dot_g(W1[wk[1]], in, oz_yerel); pk[1] = sq(dk[1]);
            }
            if (MX > 2) {
                wk[2] = node * 16 + (int)(h & 15);
                if (oz_gck) wk[2] = wk[2] * 4 + gcq;
                dk[2] = dot_g(W2m[wk[2]], in, oz_yerel); pk[2] = sq(dk[2]);
            }
            if (MX > 1) {
                for (int k = 0; k < MX; k++) in2[k] = dk[k] > 5120 ? 5120 : dk[k] < -5120 ? -5120 : dk[k];
                in2[MX] = 64;
                dot = dot_q8(WF[wfi], in2, MX + 1);
            }
            if (NN) {                                       /* girdiler Q12 */
                int q = 0;
                for (int j = 0; j < NIN0; j++) xn[q++] = in[j] * 4;   /* yerel bileşim girdileri ağa verilmez (ölçüldü: katkısı yok) */
                for (int m = 0; m < NM; m++) xn[q++] = CNT12[bk[m]->n[node]];
                xn[q++] = okf ? (flen > 64 ? 4096 : flen * 64) : 0; xn[q++] = okr ? (rlen > 64 ? 4096 : rlen * 64) : 0;
                xn[q++] = af ? mxf >> 4 : 0; xn[q++] = ar ? mxr >> 4 : 0;
                xn[q++] = nf12; xn[q++] = nr12;
                xn[q++] = node == 0 ? 4096 : 0; xn[q++] = node == 1 ? 4096 : 0; xn[q++] = node == 2 ? 4096 : 0;
                xn[q++] = dot > 16383 ? 32766 : dot < -16383 ? -32766 : dot * 2; xn[q++] = 4096;
                while (q < NNI) xn[q++] = 0;
                xmax = 0;
                for (int t = 0; t < NNI; t++) { int32_t a = xn[t] < 0 ? -xn[t] : xn[t]; if (a > xmax) xmax = a; }
                int64_t on = (int64_t)VH[NHM] * 4096;
                for (int j = 0; j < NH; j++) {
                    int64_t s = 0;
                    for (int t = 0; t < NNI; t++) s += (int64_t)WH[j][t] * xn[t];
                    int32_t z = (int32_t)rsh64(s, 24);                          /* Q12 */
                    int32_t iv = inv1(z < 0 ? -z : z);                          /* 1/(1+|z|), Q24 */
                    hh[j] = (int32_t)rsh64((int64_t)z * iv, 24);                /* softsign, Q12 */
                    hi2[j] = (int32_t)rsh64((int64_t)iv * iv, 24);              /* 1/(1+|z|)^2, Q24 */
                    on += (int64_t)VH[j] * hh[j];
                }
                dot += (int32_t)rsh64(on, 28);
            }
            int32_t pm = sq(dot), pr = pm;
            int c1 = 0, c2 = 0, c3 = 0, j1 = 0, w1 = 0;
            if (USE_SSE) {                                  /* SSE: son olasılığı küçük bağlamlara göre düzelt */
                int32_t u = (dot > 2047 ? 2047 : dot < -2047 ? -2047 : dot) + 2048;
                j1 = u >> 7; w1 = u & 127;
                c1 = node * 256 + (int)(h & 255);
                if (oz_ap1) c1 = (c1 * 4 + hk4) * 4 + gcq;
                c2 = node * 64 + (af ? (mxf > 49152 ? 2 : 1) : 0) * 16 + (okf ? 1 + (flen >= 32) : 0) * 4 + (ar ? 1 : 0) * 2 + okr;
                if (oz_aph) c2 = c2 * 4 + hl4;
                if (oz_ap2g) c2 = c2 * 4 + gcq;
                int64_t a1 = ((int64_t)APM1[c1][j1] * (128 - w1) + (int64_t)APM1[c1][j1 + 1] * w1) >> 7;
                int64_t a2 = ((int64_t)APM2[c2][j1] * (128 - w1) + (int64_t)APM2[c2][j1 + 1] * w1) >> 7;
                if (oz_ap3) {
                    c3 = (node << (2 * AP3K)) + (int)(h & (((uint64_t)1 << (2 * AP3K)) - 1));
                    int64_t a3 = ((int64_t)APM3[c3][j1] * (128 - w1) + (int64_t)APM3[c3][j1 + 1] * w1) >> 7;
                    pr = (int32_t)(((((int64_t)pm << 8) + 2 * a1 + 2 * a2 + 2 * a3) / 7 + 128) >> 8);
                } else
                    pr = (int32_t)(((((int64_t)pm << 8) + 2 * a1 + 2 * a2) / 5 + 128) >> 8);
            }
            int p16 = pr < 16 ? 16 : pr > 65520 ? 65520 : pr;
            int y;
            if (mode == 0) { y = pbit[sym][d]; enc(y, p16); } else y = dec(p16);
            int32_t yq = y << 16;
            if (oz_hat) { int32_t ae = yq - p16; if (ae < 0) ae = -ae; ehat += asr32(ae - ehat, HAR); ehk += asr32(ae - ehk, HAR2); }
            if (USE_SSE) {
                const int64_t RA = 1311, Y = (int64_t)y << 24;   /* 0,02, Q16 */
                APM1[c1][j1] += (int32_t)rsh64((Y - APM1[c1][j1]) * (128 - w1) * RA, 23);
                APM1[c1][j1 + 1] += (int32_t)rsh64((Y - APM1[c1][j1 + 1]) * w1 * RA, 23);
                APM2[c2][j1] += (int32_t)rsh64((Y - APM2[c2][j1]) * (128 - w1) * RA, 23);
                APM2[c2][j1 + 1] += (int32_t)rsh64((Y - APM2[c2][j1 + 1]) * w1 * RA, 23);
                if (oz_ap3) {
                    APM3[c3][j1] += (int32_t)rsh64((Y - APM3[c3][j1]) * (128 - w1) * RA, 23);
                    APM3[c3][j1 + 1] += (int32_t)rsh64((Y - APM3[c3][j1 + 1]) * w1 * RA, 23);
                }
            }
            if (NN) {
                int32_t e = yq - pm;                                            /* Q16 */
                for (int j = 0; j < NH; j++) {
                    int64_t g = rsh64(rsh64((int64_t)e * VH[j], 12) * hi2[j], 24);
                    g = rsh64(g * NLR, 24);
                    VH[j] = sat32(VH[j] + rsh64((int64_t)e * hh[j] * NLR, 28), WLIM);
                    uint64_t ag = (uint64_t)(g < 0 ? -g : g);
                    if (ag * (uint64_t)xmax < 32768) continue;      /* budama: bu satırın her güncellemesi kesin 0 */
                    int32_t *w = WH[j];
                    if (ag <= ((uint64_t)1 << 29)) {               /* 32 bit yol: g = gh*2^16 + gl, gl 0..65535 (aynı sonuç) */
                        int32_t gh = (int32_t)asr64(g, 16), gl = (int32_t)(g - (int64_t)gh * 65536);
                        for (int t = 0; t < NNI; t++) {
                            int32_t v = w[t] + gh * xn[t] + asr32(gl * xn[t] + 32768, 16);
                            w[t] = v > WLIM ? WLIM : v < -WLIM ? -WLIM : v;
                        }
                    } else
                        for (int t = 0; t < NNI; t++) w[t] = sat32(w[t] + rsh64(g * xn[t], 16), WLIM);
                }
                VH[NHM] = sat32(VH[NHM] + rsh64((int64_t)e * NLR, 16), WLIM);
            }
            train_g(W[ws], in, oz_yerel, yq - pk[0], LR);
            if (MX > 1) {
                train_g(W1[wk[1]], in, oz_yerel, yq - pk[1], LR);
                if (MX > 2) train_g(W2m[wk[2]], in, oz_yerel, yq - pk[2], LR);
                train(WF[wfi], in2, MX + 1, yq - pm, LR2);
            }
            if (oz_yerel) {
                const int32_t hedef = y ? 65535 : 0;
                for (int k = 0; k < NYE; k++) if (YR[k]) *yp[k] = (uint16_t)(*yp[k] + asr32(hedef - *yp[k], YR[k]));
            }
            for (int m = 0; m < NM; m++) upd(bk[m], node, y);
            if (okf) { updm(&MPF[lbf][node], y == ebf); if (y != ebf) okf = 0; }
            if (okr) { updm(&MPR[lbr][node], y == ebr); if (y != ebr) okr = 0; }
            int c = child[node][y];
            d++;
            if (c < 0) { sym = -c - 1; break; }
            node = c;
        }
        ZBIT(5);
        seq[i] = (uint8_t)sym;
        W2[i >> 5] |= (uint64_t)sym << (2 * (i & 31));
        h = (h << 2) | (uint64_t)sym;
        rc = (rc >> 2) | ((uint64_t)(3 - sym) << 62);
        if (oz_gc) gcw += asr32(((sym == 1 || sym == 2) ? 65535 : 0) - gcw, GCR);
        /* önceden getir: sonraki bazın kovaları, ters-tümleyen kovaları, k-mer dizinleri, eşleşme tablosu.
         * Veri, aşağıdaki küme işi sürerken gelir. Ters-tümleyen güncellemesi kümelerden sonraya alındı
         * (kümeler kovalara dokunmaz: sonuç aynı). */
        for (int m = 0; m < NM; m++) {
            int k = ORD[m];
            kh[m] = kova_karma(m, h & (((uint64_t)1 << (2 * k)) - 1)); ONAL(kova_adres(m, kh[m]));
            if (ir && i >= (uint64_t)k) { irh[m] = kova_karma(m, rc >> (64 - 2 * k)); ONAL(kova_adres(m, irh[m])); }
        }
        if (rm) {
            if (i + 1 >= (uint64_t)RK) {
                uint64_t km = h & (((uint64_t)1 << (2 * RK)) - 1), rkm = rc >> (64 - 2 * RK);
                int dir1 = 2 * RK <= R1B;
                ONAL(R11 + (dir1 ? km : hsh(km, 55) >> (64 - R1B)) * S11);
                ONAL(R11 + (dir1 ? rkm : hsh(rkm, 55) >> (64 - R1B)) * S11);
            }
            if (K2 && i + 1 >= (uint64_t)K2) {
                ONAL(R20 + (hsh(h & (((uint64_t)1 << (2 * K2)) - 1), 77) >> (64 - K2B)) * S20);
                ONAL(R20 + (hsh(rc >> (64 - 2 * K2), 77) >> (64 - K2B)) * S20);
            }
        }
        if (i + 1 >= ML) { ONAL(MT + (hsh(h & mML, 99) >> (64 - MTB))); ONAL(MT + (hsh(rc >> (64 - 2 * ML), 99) >> (64 - MTB))); }
        ZBIT(6);
        /* tekrar kümeleri: güncelle, yeni aday ekle, k-mer dizinlerine yaz */
        if (rm) {
            uint32_t son8 = i >= 7 ? pak8((int64_t)i - 7) : 0, tson8 = (uint32_t)(~h & 0xFFFF);
            set_upd(&KF, 1, seq, sym, (int64_t)i, son8, tson8);
            set_upd(&KR, 0, seq, sym, (int64_t)i, son8, tson8);
            ZBAS();
            /* adaylar: önce ucuz "zaten kümede mi" (L1, dallanmasız), sonra paketli k-mer karşılaştırması (tek sözcük).
             * Eski bayt bayt doğrulamayla aynı sonuç; sıra değişikliği yan etkisiz. */
            if (K2 && i + 1 >= (uint64_t)K2) {           /* ikinci ölçek: k=20 tohumlar (doğrulanmış) */
                uint64_t m2 = ((uint64_t)1 << (2 * K2)) - 1;
                uint64_t b2 = hsh(h & m2, 77) >> (64 - K2B);
                uint64_t r2 = hsh(rc >> (64 - 2 * K2), 77) >> (64 - K2B);
                uint64_t ileri = (rc >> (64 - 2 * K2)) ^ m2, ters = ~h & m2;   /* son K2 baz ileri sırada / tümleyen ters sırada */
                uint32_t *sl = R20 + r2 * S20;
                for (int st = 0; st < S20 && (REPL || NR < RMAX); st++) {
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e - K2;
                    if (pos >= 0 && !has_pos(&KR, pos) && pakk(e - K2 + 1, K2) == ters) ekle(&KR, pos, 0, seq);
                }
                sl = R20 + b2 * S20;
                for (int st = 0; st < S20 && (REPL || NF < RMAX); st++) {
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e + 1;
                    if (!has_pos(&KF, pos) && pakk(e - K2 + 1, K2) == ileri) ekle(&KF, pos, 1, seq);
                }
                if (K2S <= 1 || i % (uint64_t)K2S == 0) { memmove(sl + 1, sl, (S20 - 1) * sizeof *sl); sl[0] = (uint32_t)(i + 1); }
            }
            if (i + 1 >= (uint64_t)RK) {
                uint64_t mk = ((uint64_t)1 << (2 * RK)) - 1;
                uint64_t km = h & mk;
                uint64_t rkm = rc >> (64 - 2 * RK);
                int dir1 = 2 * RK <= R1B;
                uint64_t ik = dir1 ? km : hsh(km, 55) >> (64 - R1B), ir2 = dir1 ? rkm : hsh(rkm, 55) >> (64 - R1B);
                uint64_t ileri = rkm ^ mk, ters = ~h & mk;
                uint32_t *sl = R11 + ir2 * S11;
                for (int st = 0; st < S11 && (REPL || NR < RMAX); st++) {    /* ters: önceki kopyanın başından geriye */
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e - RK;
                    if (pos < 0) continue;
                    if (!has_pos(&KR, pos) && (dir1 || pakk(e - RK + 1, RK) == ters)) ekle(&KR, pos, 0, seq);
                }
                sl = R11 + ik * S11;
                for (int st = 0; st < S11 && (REPL || NF < RMAX); st++) {    /* ileri: önceki kopyanın devamı */
                    uint32_t c = sl[st]; if (!c) break;
                    int64_t e = (int64_t)c - 1, pos = e + 1;
                    if (!has_pos(&KF, pos) && (dir1 || pakk(e - RK + 1, RK) == ileri)) ekle(&KF, pos, 1, seq);
                }
                memmove(sl + 1, sl, (S11 - 1) * sizeof *sl); sl[0] = (uint32_t)(i + 1);
            }
            ZBIT(7);
        }
        if (ir) {                                  /* ters-tamamlayıcı yönde de öğren */
            for (int m = 0; m < NM; m++) {
                int k = ORD[m];
                if (i < (uint64_t)k) continue;
                int s2 = 3 - (int)((h >> (2 * k)) & 3);
                Bucket *b = kova_al(m, irh[m]);
                for (int dd = 0; dd < plen[s2]; dd++) upd(b, pnode[s2][dd], pbit[s2][dd]);
            }
        }
        ZBAS();
        /* eşleşme modelleri */
        if (flen) { if (sym == psf) { flen++; fptr++; } else flen = 0; }
        if (rlen) { if (sym == psr) { rlen++; rptr--; if (rptr < 0) rlen = 0; } else rlen = 0; }
        if (flen > 65000) flen = 65000;
        if (rlen > 65000) rlen = 65000;
        if (i + 1 >= ML) {
            uint64_t kf = hsh(h & mML, 99) >> (64 - MTB);
            if (!rlen) {
                uint64_t kr = hsh(rc >> (64 - 2 * ML), 99) >> (64 - MTB);
                int64_t cand = MT[kr];
                if (cand >= ML + 1) {
                    int ok = 1;
                    for (int t = 0; t < ML && ok; t++) ok = seq[cand - ML + t] == 3 - seq[i - t];
                    if (ok) { rptr = cand - ML - 1; rlen = ML; }
                }
            }
            if (!flen) {
                int64_t cand = MT[kf];
                if (cand > 0) {
                    int ok = 1;
                    for (int t = 0; t < ML && ok; t++) ok = seq[cand - ML + t] == seq[i + 1 - ML + t];
                    if (ok) { fptr = cand; flen = ML; }
                }
            }
            MT[kf] = (uint32_t)(i + 1);
        }
        ZBIT(8);
    }
#ifdef ZAMAN
    { double t = 0; for (int k = 0; k < 9; k++) t += (double)ZS[k];
      static const char *ad[9] = {"kume guncelle", "kume normalize", "kume sikistir+indel", "kume dagilim", "kova bul",
                                  "bit dongusu (karistirici, ag, SSE)", "ters-tumleyen guncelle", "aday + k-mer dizini", "esleme modeli"};
      fprintf(stderr, "ZAMAN toplam %.0f dongu/baz\n", t / (double)(n ? n : 1));
      for (int k = 0; k < 9; k++) fprintf(stderr, "  %-36s %5.1f%%  %6.0f dongu/baz\n", ad[k], 100.0 * ZS[k] / t, (double)ZS[k] / (double)(n ? n : 1)); }
#endif
    if (!SESSIZ && isatty(2)) fprintf(stderr, "\n");
    free(W2); W2 = NULL;
}

/* ==================== metin modeli ====================
 * Küçük akışlar (başlık satırları, satır düzeni, istisnalar, büyük/küçük harf maskesi) ve ham kip için bayt düzeyinde
 * bağlam karıştırma: 0, 1, 2, 3, 4, 6 bayt bağlamları, tamsayı karıştırıcı (bitin bayt içindeki önekiyle seçilir) + SSE. */
#define MTO 6
static const int MTORD[MTO] = {0, 1, 2, 3, 4, 6};
#define MTN 30                                  /* sayaç sınırı: metin daha çabuk uyum ister */
#define MLR 251658                              /* karıştırıcı öğrenme hızı 0,015, Q24 */
typedef struct {
    int bit;
    uint16_t *p[MTO]; uint8_t *n[MTO];
    int32_t w[256][MTO + 1];
    int32_t apm[256][AB];
    uint32_t hk[MTO], idx[MTO];
    uint64_t gecmis;
    int c0;
} Metin;
static Metin *metin_yeni(uint64_t ham) {          /* tablo boyu ham uzunluktan türetilir: açıcı aynısını kurar */
    Metin *m = (Metin *)calloc(1, sizeof *m);
    if (!m) { fprintf(stderr, "bellek yok\n"); exit(1); }
    m->bit = 10;
    while (m->bit < 22 && ((uint64_t)1 << m->bit) < ham * 2) m->bit++;
    for (int k = 0; k < MTO; k++) {
        size_t s = (size_t)1 << m->bit;
        m->p[k] = (uint16_t *)malloc(s * sizeof(uint16_t)); m->n[k] = (uint8_t *)calloc(s, 1);
        if (!m->p[k] || !m->n[k]) { fprintf(stderr, "bellek yok\n"); exit(1); }
        for (size_t i = 0; i < s; i++) m->p[k][i] = 32768;
    }
    for (int c = 0; c < 256; c++) for (int j = 0; j <= MTO; j++) m->w[c][j] = 1 << 22;   /* 0,25 */
    for (int j = 0; j < AB; j++) { int32_t v = sq((j - 16) * 128) << 8; for (int c = 0; c < 256; c++) m->apm[c][j] = v; }
    m->c0 = 1;
    return m;
}
static void metin_sil(Metin *m) { for (int k = 0; k < MTO; k++) { free(m->p[k]); free(m->n[k]); } free(m); }
/* bir bit: tahmin et, kodla ya da çöz, öğren */
static int metin_bit(Metin *m, int y, int coz) {
    int32_t st[MTO + 1];
    const int c0 = m->c0;
    for (int k = 0; k < MTO; k++) {
        m->idx[k] = k == 0 ? (uint32_t)c0 : ((m->hk[k] ^ ((uint32_t)c0 * 0x2545F491u)) * 0x9E3779B1u) >> (32 - m->bit);
        st[k] = ST16[m->p[k][m->idx[k]] >> 4];
    }
    st[MTO] = 64;
    int32_t dot = dot_q8(m->w[c0], st, MTO + 1), pm = sq(dot);
    int32_t u = (dot > 2047 ? 2047 : dot < -2047 ? -2047 : dot) + 2048, j1 = u >> 7, w1 = u & 127;
    int64_t a = ((int64_t)m->apm[c0][j1] * (128 - w1) + (int64_t)m->apm[c0][j1 + 1] * w1) >> 7;
    int32_t pr = (int32_t)((((int64_t)pm << 8) + 3 * a) / 4 + 128) >> 8;
    int p16 = pr < 16 ? 16 : pr > 65520 ? 65520 : pr;
    if (coz) y = dec(p16); else enc(y, p16);
    const int64_t RA = 1311, Y = (int64_t)y << 24;
    m->apm[c0][j1] += (int32_t)rsh64((Y - m->apm[c0][j1]) * (128 - w1) * RA, 23);
    m->apm[c0][j1 + 1] += (int32_t)rsh64((Y - m->apm[c0][j1 + 1]) * w1 * RA, 23);
    train(m->w[c0], st, MTO + 1, (y << 16) - pm, MLR);
    for (int k = 0; k < MTO; k++) {
        uint16_t *p = &m->p[k][m->idx[k]]; uint8_t *n = &m->n[k][m->idx[k]];
        int v = *p;
        v += (int)asr64((int64_t)((y ? 65535 : 0) - v) * RT[*n], 16);
        *p = (uint16_t)(v < 32 ? 32 : v > 65503 ? 65503 : v);
        if (*n < MTN) (*n)++;
    }
    m->c0 = c0 * 2 + y;
    if (m->c0 >= 256) {                             /* bayt bitti: bağlam karmalarını yenile */
        m->gecmis = (m->gecmis << 8) | (uint64_t)(m->c0 & 255);
        for (int k = 1; k < MTO; k++) {
            uint64_t c = MTORD[k] >= 8 ? m->gecmis : m->gecmis & (((uint64_t)1 << (8 * MTORD[k])) - 1);
            m->hk[k] = (uint32_t)(hsh(c, 200 + MTORD[k]) >> 32);
        }
        m->c0 = 1;
    }
    return y;
}
static void metin_kodla(Metin *m, int c) { for (int j = 7; j >= 0; j--) metin_bit(m, (c >> j) & 1, 0); }
static int metin_coz(Metin *m) { int c = 0; for (int j = 0; j < 8; j++) c = (c << 1) | metin_bit(m, 0, 1); return c; }
static void akis_sikistir(const Tampon *ham, Tampon *sik) {   /* tampon -> tampon */
    if (!ham->n) return;
    Metin *m = metin_yeni(ham->n);
    OB = sik; kod_bas();
    for (size_t i = 0; i < ham->n; i++) metin_kodla(m, ham->b[i]);
    kod_bitir(); OB = NULL;
    metin_sil(m);
}
static int akis_ac(const uint8_t *sik, size_t sn, uint64_t hn, Tampon *ham) {   /* 0: hata */
    if (!hn) return 1;
    if (hn > ((uint64_t)1 << 40)) return 0;
    Metin *m = metin_yeni(hn);
    IB = sik; IL = sn; IP = 0; ac_bas();
    for (uint64_t i = 0; i < hn; i++) tb_bayt(ham, metin_coz(m));
    IB = NULL;
    metin_sil(m);
    return 1;
}

/* ==================== FASTA kapsayıcısı ====================
 * Girdi satırlara '\n' ile bölünür ('\n'den hemen önceki '\r' satır sonuna aittir). '>' ile başlayan satırlar metin satırıdır
 * (içerikleri "başlıklar" akışına). Diğer satırlar dizi satırıdır; baytları "kalıntı"dır:
 *   ACGT / acgt -> DNA akışı (2 bit) + harf maskesi (büyük/küçük koşuları, yalnız ACGT üzerinde)
 *   başka her bayt (N, n, IUPAC, '-', boşluk, ...) -> istisna koşuları: (önceki koşudan boşluk, bayt, uzunluk)
 * Satır düzeni: her blok (metin satırları arasındaki dizi satırları) satır uzunluklarının koşu uzunluğu kodlaması.
 * Satır sonları: ilk satırın türü (LF/CRLF) temel; farklı olan satırların sırası listelenir. Her bayt geri gelir. */
enum { AK_METIN, AK_DUZEN, AK_IST, AK_MASKE, AKN };
typedef struct {
    Tampon ak[AKN];
    uint64_t T, R, n, istsay, satir, oz;
    int son_nl, cr0;
} Ayr;
static const char *AKAD[AKN] = {"basliklar", "duzen", "istisnalar", "maske"};

typedef struct {                                   /* ayrıştırıcı durumu */
    Ayr *a; uint8_t *seq;
    Tampon blok, dev, govde;
    uint64_t bloksay, run_uz, run_say, satir_uz, son_dev, devsay, mrun, ist_bas, ist_uz, ist_son;
    int satir_bas, tur, bek_cr, cr0_belli, kucuk, ist_acik, ist_b;
} Ays;
static uint8_t KLUT[256];
static void ays_ist_bitir(Ays *s) {
    if (!s->ist_acik) return;
    tb_vu(&s->a->ak[AK_IST], s->ist_bas - s->ist_son); tb_bayt(&s->a->ak[AK_IST], s->ist_b); tb_vu(&s->a->ak[AK_IST], s->ist_uz - 1);
    s->ist_son = s->ist_bas + s->ist_uz; s->ist_acik = 0; s->a->istsay++;
}
static inline void ays_kalinti(Ays *s, int c) {
    Ayr *a = s->a;
    uint8_t v = KLUT[c];
    if (v < 8) {
        int kc = v >> 2;
        if (kc != s->kucuk) { tb_vu(&a->ak[AK_MASKE], s->mrun); s->mrun = 0; s->kucuk = kc; }
        s->mrun++;
        s->seq[a->n++] = v & 3;
    } else {
        if (s->ist_acik && c == s->ist_b && a->R == s->ist_bas + s->ist_uz) s->ist_uz++;
        else { ays_ist_bitir(s); s->ist_acik = 1; s->ist_b = c; s->ist_bas = a->R; s->ist_uz = 1; }
    }
    a->R++;
}
static void ays_run_bitir(Ays *s) {
    if (!s->run_say) return;
    tb_vu(&s->blok, s->run_uz); tb_vu(&s->blok, s->run_say - 1); s->bloksay++; s->run_say = 0;
}
static void ays_blok_bitir(Ays *s) {
    ays_run_bitir(s);
    tb_vu(&s->govde, s->bloksay); tb_ekle(&s->govde, s->blok.b, s->blok.n);
    s->blok.n = 0; s->bloksay = 0;
}
static void ays_satir_bitir(Ays *s, int cr) {
    if (s->satir_bas) s->tur = 0;                 /* boş satır: uzunluğu 0 olan dizi satırı */
    if (!s->cr0_belli) { s->a->cr0 = cr; s->cr0_belli = 1; }
    else if (cr != s->a->cr0) { tb_vu(&s->dev, s->a->satir - s->son_dev); s->son_dev = s->a->satir; s->devsay++; }
    if (s->tur) { tb_bayt(&s->a->ak[AK_METIN], '\n'); s->a->T++; ays_blok_bitir(s); }
    else if (s->run_say && s->satir_uz == s->run_uz) s->run_say++;
    else { ays_run_bitir(s); s->run_uz = s->satir_uz; s->run_say = 1; }
    s->a->satir++; s->satir_bas = 1; s->satir_uz = 0;
}
static inline void ays_icerik(Ays *s, int c) {
    if (s->satir_bas) { s->satir_bas = 0; s->tur = c == '>'; if (s->tur) return; }
    if (s->tur) tb_bayt(&s->a->ak[AK_METIN], c);
    else { ays_kalinti(s, c); s->satir_uz++; }
}
static int ayristir(FILE *f, Ayr *a, uint8_t *seq) {   /* 0: okuma hatası */
    memset(KLUT, 255, sizeof KLUT);
    for (int i = 0; i < 4; i++) { KLUT[(uint8_t)BS[i]] = (uint8_t)i; KLUT[(uint8_t)(BS[i] + 32)] = (uint8_t)(4 + i); }
    Ays s; memset(&s, 0, sizeof s); s.a = a; s.seq = seq; s.satir_bas = 1;
    uint64_t oz = 0xcbf29ce484222325ULL;
    enum { BL = 1 << 20 }; unsigned char *buf = (unsigned char *)malloc(BL); size_t r;
    if (!buf) { fprintf(stderr, "bellek yok\n"); exit(1); }
    while ((r = fread(buf, 1, BL, f)) > 0) {
        for (size_t j = 0; j < r; j++) {
            int c = buf[j];
            oz = (oz ^ (uint64_t)c) * 0x100000001b3ULL;
            if (s.bek_cr) { s.bek_cr = 0; if (c == '\n') { ays_satir_bitir(&s, 1); continue; } ays_icerik(&s, '\r'); }
            if (c == '\r') { s.bek_cr = 1; continue; }
            if (c == '\n') { ays_satir_bitir(&s, 0); continue; }
            ays_icerik(&s, c);
        }
    }
    int hata = ferror(f);
    free(buf);
    if (s.bek_cr) ays_icerik(&s, '\r');
    if (!s.satir_bas) { a->son_nl = 0; ays_satir_bitir(&s, s.cr0_belli ? a->cr0 : 0); } else a->son_nl = 1;
    ays_blok_bitir(&s); ays_ist_bitir(&s);
    Tampon *d = &a->ak[AK_DUZEN];                  /* düzen = T, bloklar, satır sonu sapmaları */
    tb_vu(d, a->T); tb_ekle(d, s.govde.b, s.govde.n); tb_vu(d, s.devsay); tb_ekle(d, s.dev.b, s.dev.n);
    tb_bosalt(&s.govde); tb_bosalt(&s.blok); tb_bosalt(&s.dev);
    a->oz = oz;
    return !hata;
}

/* ---- geri kurma: akışlardan özgün baytlar (tamponlu yazıcı, yazarken özet) ---- */
typedef struct { FILE *f; uint8_t *b; size_t n; uint64_t oz, top; int hata; } Yazici;
static inline void y_bayt(Yazici *y, int c) {
    y->b[y->n++] = (uint8_t)c; y->oz = (y->oz ^ (uint64_t)(uint8_t)c) * 0x100000001b3ULL; y->top++;
    if (y->n == (1 << 20)) { if (fwrite(y->b, 1, y->n, y->f) != y->n) y->hata = 1; y->n = 0; }
}
static void y_bitir(Yazici *y) { if (y->n && fwrite(y->b, 1, y->n, y->f) != y->n) y->hata = 1; y->n = 0; }
typedef struct {                                   /* kalıntı kaynağı: istisna koşuları + DNA + maske */
    const uint8_t *seq; uint64_t n, bi, r;
    Okur ist; uint64_t ibas, iuz; int ib, ivar;
    Okur mas; uint64_t mkal; int kucuk;
    int hata;
} Kaynak;
static void kay_ist_sonraki(Kaynak *k) {
    if (k->ist.i >= k->ist.n) { k->ivar = 0; return; }
    uint64_t bosluk = ok_vu(&k->ist); k->ib = ok_bayt(&k->ist); uint64_t uz = ok_vu(&k->ist);
    if (k->ist.hata || uz >= ((uint64_t)1 << 62) || bosluk >= ((uint64_t)1 << 62)) { k->hata = 1; k->ivar = 0; return; }
    k->ibas = (k->ivar ? k->ibas + k->iuz : 0) + bosluk; k->iuz = uz + 1; k->ivar = 1;
    if (KLUT[k->ib] < 8) k->hata = 1;             /* istisna ACGT olamaz */
}
static void kay_mas_sonraki(Kaynak *k) {
    k->kucuk ^= 1;
    k->mkal = k->mas.i < k->mas.n ? ok_vu(&k->mas) : UINT64_MAX;
}
static void kalinti_yaz(Kaynak *k, Yazici *y, uint64_t say) {
    while (say && !k->hata) {
        if (k->ivar && k->r == k->ibas) {          /* istisna koşusu */
            uint64_t m = k->iuz < say ? k->iuz : say;
            for (uint64_t t = 0; t < m; t++) y_bayt(y, k->ib);
            k->r += m; say -= m; k->ibas += m; k->iuz -= m;
            if (!k->iuz) kay_ist_sonraki(k);
            continue;
        }
        if (k->ivar && k->ibas < k->r) { k->hata = 1; return; }
        uint64_t m = say;
        if (k->ivar && k->ibas - k->r < m) m = k->ibas - k->r;
        for (uint64_t t = 0; t < m; t++) {
            if (k->bi >= k->n) { k->hata = 1; return; }
            while (!k->mkal) kay_mas_sonraki(k);
            k->mkal--;
            y_bayt(y, BS[k->seq[k->bi++]] + (k->kucuk ? 32 : 0));
        }
        k->r += m; say -= m;
    }
}
static int geri_kur(const Ayr *a, const uint8_t *seq, Yazici *y) {   /* 0: akışlar tutarsız (bozuk dosya) */
    memset(KLUT, 255, sizeof KLUT);
    for (int i = 0; i < 4; i++) { KLUT[(uint8_t)BS[i]] = (uint8_t)i; KLUT[(uint8_t)(BS[i] + 32)] = (uint8_t)(4 + i); }
    Okur d = {a->ak[AK_DUZEN].b, a->ak[AK_DUZEN].n, 0, 0};
    uint64_t TS = ok_vu(&d), satir = 0;
    if (d.hata || TS > a->ak[AK_METIN].n) return 0;
    size_t govde = d.i;
    for (uint64_t b = 0; b <= TS && !d.hata; b++) {   /* ön tarama: satır sayısı (son satırı bilmek için) */
        uint64_t nr = ok_vu(&d);
        for (uint64_t j = 0; j < nr && !d.hata; j++) {
            ok_vu(&d); uint64_t say = ok_vu(&d) + 1;
            if (say > ((uint64_t)1 << 40) || satir + say > ((uint64_t)1 << 41)) return 0;
            satir += say;
        }
        if (nr > d.n) return 0;
    }
    satir += TS;
    uint64_t devsay = ok_vu(&d);
    if (d.hata || devsay > satir) return 0;
    Okur dev = {d.b, d.n, d.i, 0};
    uint64_t dev_sonraki = devsay ? ok_vu(&dev) : UINT64_MAX, devkal = devsay;
    Kaynak k; memset(&k, 0, sizeof k);
    k.seq = seq; k.n = a->n;
    k.ist = (Okur){a->ak[AK_IST].b, a->ak[AK_IST].n, 0, 0}; kay_ist_sonraki(&k);
    k.mas = (Okur){a->ak[AK_MASKE].b, a->ak[AK_MASKE].n, 0, 0}; k.kucuk = 1; kay_mas_sonraki(&k);
    Okur mt = {a->ak[AK_METIN].b, a->ak[AK_METIN].n, 0, 0};
    d.i = govde;
    uint64_t si = 0;                               /* satır sırası */
    #define SATIR_SONU() do { \
        int cr = a->cr0; \
        if (si == dev_sonraki) { cr ^= 1; if (--devkal) { uint64_t dd = ok_vu(&dev); if (!dd) return 0; dev_sonraki += dd; } else dev_sonraki = UINT64_MAX; } \
        if (si + 1 < satir || a->son_nl) { if (cr) y_bayt(y, '\r'); y_bayt(y, '\n'); } \
        si++; } while (0)
    for (uint64_t b = 0; b <= TS; b++) {
        if (b > 0) {                               /* metin satırı */
            y_bayt(y, '>');
            for (;;) { int c = ok_bayt(&mt); if (mt.hata) return 0; if (c == '\n') break; y_bayt(y, c); }
            SATIR_SONU();
        }
        uint64_t nr = ok_vu(&d);
        for (uint64_t j = 0; j < nr; j++) {
            uint64_t uz = ok_vu(&d), say = ok_vu(&d) + 1;
            if (d.hata) return 0;
            for (uint64_t t = 0; t < say; t++) { kalinti_yaz(&k, y, uz); if (k.hata) return 0; SATIR_SONU(); }
        }
    }
    #undef SATIR_SONU
    if (d.hata || dev.hata || devkal || si != satir) return 0;
    if (mt.i != mt.n || k.bi != k.n || k.ivar || k.ist.hata || k.mas.hata || k.mas.i != k.mas.n || k.hata) return 0;
    return 1;
}

/* ==================== dosya biçimi VSC7 (küçük-endian, değişken uzunluklu alanlar) ====================
 * "VSC7" | u8 alt sürüm | u8 kip (0: FASTA/DNA, 1: ham, 2: sakla) | vu dosya boyu | u64 dosyanın FNV-1a 64 özeti
 * alt sürüm: dosyayı açmak için gereken en düşük biçim sürümü. 0: v0.6-v0.8 de açar (kip 1, kip 2, boş dizi ya da v0.8 modeli);
 *            1: v0.9 modeli (YER/OZ alanları) kullanılmış. 2: v0.10'un varsayılanı (-7: v0.9 varsayılanı, düzeltici ağ kapalı)
 *            b2 = 1 ile yazılmış. 3: 2 bit DNA akışı (seviye 0, bayrak b3). Açıcı 0..3'ü kabul eder.
 * kip 1: ardından dosyanın tamamı metin modeliyle, dosya sonuna kadar. kip 2: dosyanın kendisi (sıkışmayan veri).
 * kip 0: u8 bayrak (b0 son satır sonu var, b1 temel satır sonu CRLF, b2 model ayarları varsayılan, b3 2 bit DNA akışı) | vu baz sayısı n
 *        b3 = 1 (seviye 0): model alanları yok; 4 akış ham saklanır (sıkışık boy = ham boy); DNA akışı ceil(n/4) bayt,
 *        her baytta 4 baz, ilk baz en üst iki bitte (A=0 C=1 G=2 T=3), son bayttaki boş bitler 0.
 *        n > 0 ise: u8 HBH K2B MTB R1B; varsayılan değilse: ağaç türü, ağaç sırası, ir, model bayrakları (rm sse indel nn repl),
 *                   K2 K2S MX NLIM NH RK S11 PA4 PB4 (u8), vu RMAX, 8 x zz RG RBETA RLIM IND_T LWINIT LR LR2 NLR
 *                   alt sürüm 1 ise ardından: u8 YER, vu OZ, 5 x u8 YR, u8 HAR HAR2 GCR, 9 x vu HAE[3] HAE2[3] GCE[3]
 *        b2 = 1 (varsayılan): alt sürüm 0'da v0.8'in, 1'de v0.9'un (-8), 2'de v0.10'un (-7) varsayılan modeli.
 *        4 akış (başlıklar, düzen, istisnalar, maske): vu ham boy; ham boy > 0 ise vu sıkışık boy
 *        akışların verisi sırayla; ardından DNA akışı dosya sonuna kadar. */
#define VAR_AGAC "cift:ATCG"
static int varsayilan_mi(const char *agac, int ir, int rm) {
    return !strcmp(agac, VAR_AGAC) && ir == 1 && rm == 1 && USE_SSE == 1 && USE_INDEL == 1 && NN == 1 && REPL == 1 &&
           K2 == 20 && K2S == 1 && MX == 3 && NLIM == 255 && NH == 32 && RK == 12 && S11 == 16 && PA4 == 6 && PB4 == 2 &&
           RMAX == 64 && RG == 58982 && RBETA == 58982 && RLIM == (9 << 16) && IND_T == (1 << 16) && LWINIT == -435412 &&
           LR == 67109 && LR2 == 33554 && NLR == 201327;
}
static int yeni_model(void) { return YER != 1 || OZ != 0; }     /* v0.9 özelliği açık mı (dosya alt sürüm 1 olur) */
static void yeni_ayar(int ac) {                                  /* v0.9 alanları: ac = 1 varsayılan, 0 kapalı (v0.8 modeli) */
    static const int yr[NYE] = {4, 6, 4, 4, 5};
    static const int he[3] = {9830, 19660, 26214}, ge[3] = {21627, 27525, 34079};
    YER = ac ? 2 : 1; OZ = ac ? OZ_HEPSI : 0; HAR = 6; HAR2 = 3; GCR = 5;
    for (int k = 0; k < NYE; k++) YR[k] = yr[k];
    for (int k = 0; k < 3; k++) { HAE[k] = HAE2[k] = he[k]; GCE[k] = ge[k]; }
}
static int yeni_varsayilan(void) {
    return YER == 2 && OZ == OZ_HEPSI && YR[0] == 4 && YR[1] == 6 && YR[2] == 4 && YR[3] == 4 && YR[4] == 5 && HAR == 6 && HAR2 == 3 && GCR == 5 &&
           HAE[0] == 9830 && HAE[1] == 19660 && HAE[2] == 26214 && HAE2[0] == 9830 && HAE2[1] == 19660 && HAE2[2] == 26214 &&
           GCE[0] == 21627 && GCE[1] == 27525 && GCE[2] == 34079;
}
static uint64_t zz(int32_t v) { return v >= 0 ? (uint64_t)v << 1 : (((uint64_t)(-(int64_t)v)) << 1) - 1; }
static int32_t zzc(uint64_t u) { return (u & 1) ? (int32_t)(-(int64_t)(u >> 1) - 1) : (int32_t)(u >> 1); }
static void p64t(Tampon *t, uint64_t v) { for (int i = 0; i < 8; i++) tb_bayt(t, (int)(v >> (8 * i)) & 255); }
static uint64_t g64o(Okur *o) { uint64_t v = 0; for (int i = 0; i < 8; i++) v |= (uint64_t)ok_bayt(o) << (8 * i); return v; }

static int ayar_gecerli(void) {                   /* hem sıkıştırırken hem açarken aynı denetim */
    return (K2 == 0 || K2 == 20) && HBH >= 12 && HBH <= 34 && K2B >= 10 && K2B <= 32 && MTB >= 10 && MTB <= 32 &&
           K2S >= 1 && K2S <= 255 && MX >= 1 && MX <= NMX && NLIM >= 1 && NLIM <= 255 && NH >= 1 && NH <= NHM &&
           RK >= 8 && RK <= 31 && R1B >= 16 && R1B <= 32 && S11 >= 1 && S11 <= 255 && RMAX >= 1 && RMAX <= RCAP &&
           PA4 >= 1 && PA4 <= 255 && PB4 >= 1 && PB4 <= 255 && RG >= 0 && RG <= 65536 && RBETA >= 0 && RBETA <= 65536 &&
           RLIM > 0 && RLIM <= (64 << 16) && IND_T >= 0 && IND_T <= (64 << 16) && LWINIT >= LMIN && LWINIT <= 0 &&
           LR >= 0 && LR <= (1 << 24) && LR2 >= 0 && LR2 <= (1 << 24) && NLR >= 0 && NLR <= (1 << 24) &&
           USE_SSE >= 0 && USE_SSE <= 1 && USE_INDEL >= 0 && USE_INDEL <= 1 && NN >= 0 && NN <= 1 && REPL >= 0 && REPL <= 1 &&
           (YER == 1 || YER == 2) && OZ >= 0 && OZ <= OZ_HEPSI && HAR >= 1 && HAR <= 15 && HAR2 >= 1 && HAR2 <= 15 && GCR >= 1 && GCR <= 15 &&
           YR[0] >= 0 && YR[0] <= 15 && YR[1] >= 0 && YR[1] <= 15 && YR[2] >= 0 && YR[2] <= 15 && YR[3] >= 0 && YR[3] <= 15 && YR[4] >= 0 && YR[4] <= 15 &&
           HAE[0] >= 0 && HAE[0] <= HAE[1] && HAE[1] <= HAE[2] && HAE[2] <= 65536 &&
           HAE2[0] >= 0 && HAE2[0] <= HAE2[1] && HAE2[1] <= HAE2[2] && HAE2[2] <= 65536 &&
           GCE[0] >= 0 && GCE[0] <= GCE[1] && GCE[1] <= GCE[2] && GCE[2] <= 65536;
}

static uint64_t boyut_coz(const char *s) {      /* "13.7G", "14000M", "512K", "123456789" (K/M/G/T = 1024 tabanlı) */
    char *e; double v = strtod(s, &e);
    switch (*e) { case 't': case 'T': v *= 1024; /* fallthrough */
                  case 'g': case 'G': v *= 1024; /* fallthrough */
                  case 'm': case 'M': v *= 1024; /* fallthrough */
                  case 'k': case 'K': v *= 1024; break; default: break; }
    if (!(v > 0) || v > 1e18) { fprintf(stderr, "gecersiz boyut: %s\n", s); exit(1); }
    return (uint64_t)v;
}
/* ayar ortam değişkenleri: yalnız sıkıştırırken okunur, sabit noktaya çevrilip dosyaya yazılır */
static void ortam_i(const char *k, int *v) { const char *s = getenv(k); if (s) *v = atoi(s); }
static void ortam_q(const char *k, int32_t *v, double olcek) {
    const char *s = getenv(k); if (!s) return;
    double d = atof(s) * olcek; *v = (int32_t)(d < 0 ? d - 0.5 : d + 0.5);
}
static int IR_ELLE = 0, ESKI = 0;                 /* ESKI: -E, v0.8 modeli */
static int R1B_ELLE = 0, SEVIYE = 7, TAVAN = 22, R1TAVAN = 22, IR_SEV = -1;
static int IKIBIT = 0;                                    /* seviye 0: desen aramadan 2 bit paketleme */
/* Yelpaze (v0.11): 0 = 2 bit; 1 ve 2 henüz yok (yeni yöntemler); 3..9 = v0.10'un -1, -3, -5, -6, -7, -8, -9 ayarları. */
static const int SEV_ESKI[10] = {0, 0, 0, 1, 3, 5, 6, 7, 8, 9};
/* hız seviyeleri: yalnız model ayarlarını seçer (dosya biçimi aynı; ayarlar başlığa yazılır). 8 = varsayılan model.
 * chr21_5M'de (2,1 GHz Xeon) ölçülmüş noktalar. */
static void seviye_uygula(int yeni_sv, int *rm) {
    (void)rm;
    if (yeni_sv == 0) { IKIBIT = 1; return; }
    const int sv = SEV_ESKI[yeni_sv];                     /* aşağıdaki numaralar v0.10'unkiler */
    if (sv <= 7) NN = 0;                                  /* düzeltici ağ yalnız 8 ve 9'da (v0.9: katkısı ortalamada ~0, süresi +%25) */
    if (sv <= 3) { K2 = 0; MX = 1; USE_SSE = 0; IR_SEV = 0; TAVAN = 20; R1TAVAN = 20; }   /* hafif: ~120 MB */
    if (ESKI) yeni_ayar(0);
    else if (sv == 1) { YER = 1; OZ = OZ_HAT2; }    /* en hızlı seviye: yalnız bedava olan (1. karıştırıcıda kısa pencereli hata sınıfı) */
    switch (sv) {
    case 1: RMAX = 2; S11 = 2; break;
    case 2: RMAX = 4; S11 = 2; break;
    case 3: RMAX = 8; S11 = 4; break;
    case 4: RMAX = 8; S11 = 4; K2 = 0; R1TAVAN = 20; break;
    case 5: RMAX = 16; S11 = 8; K2 = 0; break;
    case 6: RMAX = 32; S11 = 8; break;
    case 7: break;
    case 8: break;
    case 9: RMAX = 128; S11 = 32; TAVAN = 24; break;   /* en yüksek oran: daha çok işaretçi, büyük tablolar (~2,3 GB) */
    }
}
static void ortam_l(const char *ad, int *v, int n) {             /* "a,b,c": virgülle ayrılmış n tamsayı (eksik kalanlar değişmez) */
    const char *s = getenv(ad);
    for (int k = 0; s && *s && k < n; k++) { char *e; long x = strtol(s, &e, 10); if (e == s) break; v[k] = (int)x; s = *e == ',' ? e + 1 : e; }
}
static void ortam_oku(int *rm) {
    ortam_i("DNACM_RM", rm); ortam_i("DNACM_SSE", &USE_SSE); ortam_i("DNACM_INDEL", &USE_INDEL); ortam_i("DNACM_K2", &K2);
    ortam_i("DNACM_RMAX", &RMAX); ortam_i("DNACM_MX", &MX); ortam_i("DNACM_NLIM", &NLIM); ortam_i("DNACM_NN", &NN);
    ortam_i("DNACM_NH", &NH); ortam_i("DNACM_RK", &RK); ortam_i("DNACM_S11", &S11); ortam_i("DNACM_REPL", &REPL);
    ortam_i("DNACM_YER", &YER); ortam_i("DNACM_OZ", &OZ); ortam_i("DNACM_HAR", &HAR); ortam_i("DNACM_HAR2", &HAR2); ortam_i("DNACM_GCR", &GCR);
    ortam_l("DNACM_YR", YR, NYE); ortam_l("DNACM_HAE", HAE, 3); ortam_l("DNACM_HAE2", HAE2, 3); ortam_l("DNACM_GCE", GCE, 3);
    if (getenv("DNACM_R1B")) { ortam_i("DNACM_R1B", &R1B); R1B_ELLE = 1; }
    ortam_q("DNACM_RG", &RG, 65536); ortam_q("DNACM_RBETA", &RBETA, 65536); ortam_q("DNACM_RLIM", &RLIM, 65536);
    ortam_q("DNACM_IND_T", &IND_T, 65536); ortam_q("DNACM_LR", &LR, 16777216); ortam_q("DNACM_LR2", &LR2, 16777216);
    ortam_q("DNACM_NLR", &NLR, 16777216);
    int32_t pa = PA4, pb = PB4; ortam_q("DNACM_PA", &pa, 4); ortam_q("DNACM_PB", &pb, 4); PA4 = pa; PB4 = pb;
    const char *s = getenv("DNACM_WINIT");
    if (s) {                                      /* log2(WINIT), Q16; tamsayı log2 ile */
        double w = atof(s);
        if (!(w > 0 && w <= 1)) { fprintf(stderr, "DNACM_WINIT 0..1\n"); exit(1); }
        LWINIT = lg2((uint64_t)(w * 1073741824.0 + 0.5)) - (30 << 16);
    }
}

static void kullanim(void) {
    fprintf(stderr,
        "VisionC " SURUM " - DNA kayipsiz sikistirici\n"
        "  sikistir: visionc c [-0..-9] [-E] [-M butce] [-H n -K n -T n] [-S n] [-a cift:ATCG] [-i 0|1] [-q] girdi cikti.vc\n"
        "  ac      : visionc d [-q] cikti.vc geri\n"
        "  girdi: FASTA (cok kayitli, kucuk harf, N/IUPAC, CRLF dahil) ya da duz dizi; her bayt aynen geri gelir.\n"
        "         DNA olmayan dosyalar (protein vb.) genel metin modeliyle sikistirilir.\n"
        "  -0..-9  hiz/oran seviyesi (varsayilan -7): -0 desen aramadan 2 bit/baz (disk hizinda; N, maske, basliklar korunur),\n"
        "          -1 ve -2 henuz yok, -3 desen arayan en hizli (~12 kat hizli, ~120-160 MB), -4 ~6 kat hizli (oran ~%%3 kotu),\n"
        "          -5 ~2,5 kat hizli (oran ~%%0,7 kotu), -8 sinir agi acik (~%%25 yavas), -9 en yuksek oran (yavas, buyuk dosyada ~2,3 GB)\n"
        "  -M  bellek butcesi (or. 13.7G, 14000M, bayt); tablo boyutlari buna gore secilir\n"
        "  -H/-K/-T  karma baglam / k=20 dizin / eslesme tablosu bit sayisi (varsayilan: dizi boyuna gore, en cok 22)\n"
        "  -S  k=20 dizinine her n konumda bir yaz (varsayilan 1)\n"
        "  -E  eski model (v0.8): cikti v0.6-v0.8 ile de acilir, oran biraz dusuk\n");
    exit(1);
}

static int gecici_bitir(const char *gec, const char *cik) {   /* geçici dosyayı hedefin yerine koy */
#ifdef _WIN32
    remove(cik);
#endif
    if (rename(gec, cik)) { fprintf(stderr, "yeniden adlandirilamadi: %s\n", cik); remove(gec); return 0; }
    return 1;
}

static int sikistir(const char *gir, const char *cik, const char *agac, int ir, uint64_t B, int elle) {
    int rm = 1;
    if (!build_tree(agac)) { fprintf(stderr, "agac hatali: %s (or. cift:ATCG, zincir:TACG)\n", agac); return 1; }
    if (ir != 0 && ir != 1) { fprintf(stderr, "-i 0 ya da 1\n"); return 1; }
    seviye_uygula(SEVIYE, &rm);
    if (IR_SEV >= 0 && ir == 1 && !IR_ELLE) ir = IR_SEV;
    ortam_oku(&rm);
    if (rm != 0 && rm != 1) { fprintf(stderr, "DNACM_RM 0 ya da 1\n"); return 1; }
    if (!ayar_gecerli()) { fprintf(stderr, "gecersiz ayar (tablo boyutu ya da DNACM_* degiskeni)\n"); return 1; }   /* bellek ayırmadan önce */
    FILE *f = fopen(gir, "rb"); if (!f) { fprintf(stderr, "dosya yok: %s\n", gir); return 1; }
    if (fseeko(f, 0, SEEK_END)) { fprintf(stderr, "okuma hatasi\n"); return 1; }
    int64_t fl = (int64_t)ftello(f); rewind(f);
    if (fl < 0) { fprintf(stderr, "okuma hatasi\n"); return 1; }
    uint64_t boy = (uint64_t)fl;
    if (boy >= 0xFFFFFFF0ULL) { fprintf(stderr, "dosya cok buyuk (en fazla ~4,29 GB)\n"); return 1; }
    uint8_t *seq = (uint8_t *)buyuk(boy ? boy : 1);
    Ayr a; memset(&a, 0, sizeof a);
    if (!ayristir(f, &a, seq)) { fprintf(stderr, "okuma hatasi\n"); return 1; }
    int kip = boy && (a.n < boy / 4 || a.istsay > a.n / 16 + 64);   /* DNA değil: ham kip */
    Tampon h; memset(&h, 0, sizeof h);
    tb_ekle(&h, (const uint8_t *)"VSC7", 4); tb_bayt(&h, 0); tb_bayt(&h, kip); tb_vu(&h, boy); p64t(&h, a.oz);
    fo = fopen(cik, "wb"); if (!fo) { fprintf(stderr, "yazilamadi: %s\n", cik); return 1; }
    setvbuf(fo, NULL, _IOFBF, 1 << 20);
    uint64_t n = a.n;
    if (kip) {                                     /* ham: dosyanın tamamı metin modeliyle */
        for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
        free(seq); seq = NULL; n = 0;
        fwrite(h.b, 1, h.n, fo);
        rewind(f);
        if (!IKIBIT) {                             /* seviye 0: metin modeli yok, aşağıda olduğu gibi saklanır */
            Metin *m = metin_yeni(boy);
            OB = NULL; kod_bas();
            enum { BL = 1 << 20 }; unsigned char *buf = (unsigned char *)malloc(BL); size_t r;
            if (!buf) { fprintf(stderr, "bellek yok\n"); return 1; }
            while ((r = fread(buf, 1, BL, f)) > 0) for (size_t j = 0; j < r; j++) metin_kodla(m, buf[j]);
            free(buf); kod_bitir(); metin_sil(m);
        }
    } else if (IKIBIT) {                           /* seviye 0: 2 bit DNA, akışlar ham */
        h.b[4] = 3;                                /* alt sürüm 3: v0.11 ve sonrası açar */
        tb_bayt(&h, a.son_nl | a.cr0 << 1 | 8); tb_vu(&h, n);
        for (int k = 0; k < AKN; k++) { tb_vu(&h, a.ak[k].n); if (a.ak[k].n) tb_vu(&h, a.ak[k].n); }
        fwrite(h.b, 1, h.n, fo);
        for (int k = 0; k < AKN; k++) { if (a.ak[k].n) fwrite(a.ak[k].b, 1, a.ak[k].n, fo); tb_bosalt(&a.ak[k]); }
        enum { PB = 1 << 20 }; uint8_t *pb = (uint8_t *)malloc(PB);
        if (!pb) { fprintf(stderr, "bellek yok\n"); return 1; }
        for (uint64_t i = 0; i < n;) {             /* 4 baz -> 1 bayt, ilk baz en üst bitlerde */
            size_t m = 0;
            for (; m < PB && i + 4 <= n; m++, i += 4)
                pb[m] = (uint8_t)(seq[i] << 6 | seq[i + 1] << 4 | seq[i + 2] << 2 | seq[i + 3]);
            if (m < PB && i < n) {                 /* son, eksik bayt: boş bitler 0 */
                uint8_t x = 0; int j = 0;
                for (; i < n; i++, j++) x |= (uint8_t)(seq[i] << (6 - 2 * j));
                pb[m++] = x;
            }
            fwrite(pb, 1, m, fo);
        }
        free(pb);
    } else {
        if (!elle && !B) {                         /* tablo boyları dizi boyuna göre (küçük dosyada az bellek) */
            int lg = 0; while (lg < 40 && ((uint64_t)1 << lg) < n) lg++;
            int v = lg + 2 < 16 ? 16 : lg + 2 > TAVAN ? TAVAN : lg + 2;
            HBH = K2B = MTB = v; if (!R1B_ELLE) R1B = v < R1TAVAN ? v : R1TAVAN;
        }
        if (B && !elle) butce(n, rm, B);
        if (!ayar_gecerli()) {
            fprintf(stderr, "gecersiz ayar (tablo boyutu ya da DNACM_* degiskeni)\n");
            fclose(f); fclose(fo); remove(cik); temizle(seq); tb_bosalt(&h); for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
            return 1;
        }
        int yeni = n > 0 && yeni_model(), v10 = 0;
        if (yeni && NN == 0) { NN = 1; v10 = varsayilan_mi(agac, ir, rm) && yeni_varsayilan(); NN = 0; }   /* -7: v0.9 varsayılanı, ağ kapalı */
        int vars = v10 || (varsayilan_mi(agac, ir, rm) && (!yeni || yeni_varsayilan()));
        h.b[4] = (uint8_t)(v10 ? 2 : yeni);        /* alt sürüm: gereken en düşük biçim sürümü */
        tb_bayt(&h, a.son_nl | a.cr0 << 1 | vars << 2); tb_vu(&h, n);
        if (n) {
            tb_bayt(&h, HBH); tb_bayt(&h, K2B); tb_bayt(&h, MTB); tb_bayt(&h, R1B);
            if (!vars) {
                const char *q = strchr(agac, ':');
                tb_bayt(&h, agac[0] == 'z' ? 'z' : 'c');
                tb_bayt(&h, (code(q[1]) << 6) | (code(q[2]) << 4) | (code(q[3]) << 2) | code(q[4]));
                tb_bayt(&h, ir); tb_bayt(&h, rm | USE_SSE << 1 | USE_INDEL << 2 | NN << 3 | REPL << 4);
                int u[9] = {K2, K2S, MX, NLIM, NH, RK, S11, PA4, PB4};
                for (int i = 0; i < 9; i++) tb_bayt(&h, u[i]);
                tb_vu(&h, (uint64_t)RMAX);
                int32_t q8[8] = {RG, RBETA, RLIM, IND_T, LWINIT, LR, LR2, NLR};
                for (int i = 0; i < 8; i++) tb_vu(&h, zz(q8[i]));
                if (yeni) {
                    tb_bayt(&h, YER); tb_vu(&h, (uint64_t)OZ);
                    for (int i = 0; i < NYE; i++) tb_bayt(&h, YR[i]);
                    tb_bayt(&h, HAR); tb_bayt(&h, HAR2); tb_bayt(&h, GCR);
                    for (int i = 0; i < 3; i++) tb_vu(&h, (uint64_t)HAE[i]);
                    for (int i = 0; i < 3; i++) tb_vu(&h, (uint64_t)HAE2[i]);
                    for (int i = 0; i < 3; i++) tb_vu(&h, (uint64_t)GCE[i]);
                }
            }
        }
        Tampon sik[AKN]; memset(sik, 0, sizeof sik);
        for (int k = 0; k < AKN; k++) {
            akis_sikistir(&a.ak[k], &sik[k]);
            tb_vu(&h, a.ak[k].n); if (a.ak[k].n) tb_vu(&h, sik[k].n);
            if (!SESSIZ && a.ak[k].n) fprintf(stderr, "  akis %-10s %10llu -> %8llu bayt\n", AKAD[k], (unsigned long long)a.ak[k].n, (unsigned long long)sik[k].n);
        }
        fwrite(h.b, 1, h.n, fo);
        for (int k = 0; k < AKN; k++) { if (sik[k].n) fwrite(sik[k].b, 1, sik[k].n, fo); tb_bosalt(&sik[k]); tb_bosalt(&a.ak[k]); }
        if (n) {
            uint64_t plan = plan_bayt(n, rm, HBH, K2B, MTB, R1B);
            if (B && plan > B) fprintf(stderr, "uyari: secilen boyutlar butceyi asiyor (%.2f GB > %.2f GB)\n", plan / 1e9, B / 1e9);
            if (!SESSIZ) {
                fprintf(stderr, "VisionC %s | %llu bayt, %llu baz | tablolar: H=%d K=%d T=%d R=%d S=%d | plan %.2f GB", SURUM,
                        (unsigned long long)boy, (unsigned long long)n, HBH, K2B, MTB, R1B, K2S, plan / 1e9);
                if (B) fprintf(stderr, " | butce %.2f GB", B / 1e9);
                fprintf(stderr, "\n");
            }
            init(rm);
            OB = NULL; kod_bas();
            run(0, seq, n, ir, rm);
            kod_bitir();
        }
    }
    if (fflush(fo) || ferror(fo)) { fprintf(stderr, "yazma hatasi\n"); return 1; }
    int64_t szl = (int64_t)ftello(fo);
    if (fclose(fo) || szl < 0) { fprintf(stderr, "yazma hatasi\n"); return 1; }
    if (kip == 1 && (IKIBIT || (uint64_t)szl > h.n + boy)) {   /* sıkışmadı (ya da seviye 0): olduğu gibi sakla (kip 2) */
        kip = 2; h.b[5] = 2;
        fo = fopen(cik, "wb"); if (!fo) { fprintf(stderr, "yazilamadi: %s\n", cik); return 1; }
        fwrite(h.b, 1, h.n, fo); rewind(f);
        enum { BL = 1 << 20 }; unsigned char *buf = (unsigned char *)malloc(BL); size_t r;
        if (!buf) { fprintf(stderr, "bellek yok\n"); return 1; }
        while ((r = fread(buf, 1, BL, f)) > 0) fwrite(buf, 1, r, fo);
        free(buf);
        if (fflush(fo) || ferror(fo)) { fprintf(stderr, "yazma hatasi\n"); return 1; }
        szl = (int64_t)ftello(fo);
        if (fclose(fo) || szl < 0) { fprintf(stderr, "yazma hatasi\n"); return 1; }
    }
    fclose(f);
    tb_bosalt(&h);
    temizle(seq);
    double t = simdi() - T0; long kb = tepe_kb();
    printf("SONUC mod=c surum=%s kip=%s boy=%llu n=%llu bayt=%llu bpb=%.6f sure_s=%.1f tepe_MB=%.1f H=%d K=%d T=%d S=%d\n", SURUM,
           kip == 2 ? "sakla" : kip ? "ham" : IKIBIT ? "2bit" : "dna", (unsigned long long)boy, (unsigned long long)n, (unsigned long long)szl,
           n ? 8.0 * (double)szl / (double)n : 0.0, t, kb / 1024.0, HBH, K2B, MTB, K2S);
    return 0;
}

static int ac(const char *gir, const char *cik) {
    fi = fopen(gir, "rb"); if (!fi) { fprintf(stderr, "dosya yok: %s\n", gir); return 1; }
    setvbuf(fi, NULL, _IOFBF, 1 << 20);
    if (fseeko(fi, 0, SEEK_END)) { fprintf(stderr, "okuma hatasi\n"); return 1; }
    int64_t fsz = (int64_t)ftello(fi); rewind(fi);
    uint8_t hb[512]; size_t hn = fread(hb, 1, sizeof hb, fi);
    Okur o = {hb, hn, 0, 0};
    uint64_t boy = 0, oz = 0, n = 0; int kip = 0, bayrak = 0, ir = 1, rm = 1;
    char agac[16]; snprintf(agac, sizeof agac, "%s", VAR_AGAC);
    uint64_t ahn[AKN] = {0}, asn[AKN] = {0};
    int ikibit = 0;
    int iyi = hn >= 6 && !memcmp(hb, "VSC7", 4) && hb[4] <= 3 && hb[5] <= 2;
    const int alt = iyi ? hb[4] : 0;
    if (iyi) {
        o.i = 6; kip = hb[5]; boy = ok_vu(&o); oz = g64o(&o);
        iyi = !o.hata && boy < 0xFFFFFFF0ULL;
    }
    if (iyi && !kip) {
        bayrak = ok_bayt(&o); n = ok_vu(&o);
        ikibit = bayrak >> 3 & 1;
        iyi = !o.hata && bayrak <= 15 && n <= boy && (ikibit ? alt == 3 && !(bayrak & 4) : alt <= 2);
        if (iyi && n && !ikibit) {
            HBH = ok_bayt(&o); K2B = ok_bayt(&o); MTB = ok_bayt(&o); R1B = ok_bayt(&o);
            yeni_ayar(alt >= 1);                    /* alt sürüm 0: v0.8 modeli; 1, 2: v0.9 alanları varsayılan (aşağıda değişebilir) */
            if (alt == 2 && (bayrak & 4)) NN = 0;   /* alt sürüm 2'nin varsayılanı: düzeltici ağ kapalı (-7) */
            if (!(bayrak & 4)) {
                int tur = ok_bayt(&o), sira = ok_bayt(&o);
                ir = ok_bayt(&o); int mb = ok_bayt(&o);
                snprintf(agac, sizeof agac, "%s:%c%c%c%c", tur == 'z' ? "zincir" : "cift", BS[(sira >> 6) & 3], BS[(sira >> 4) & 3], BS[(sira >> 2) & 3], BS[sira & 3]);
                rm = mb & 1; USE_SSE = mb >> 1 & 1; USE_INDEL = mb >> 2 & 1; NN = mb >> 3 & 1; REPL = mb >> 4 & 1;
                K2 = ok_bayt(&o); K2S = ok_bayt(&o); MX = ok_bayt(&o); NLIM = ok_bayt(&o); NH = ok_bayt(&o);
                RK = ok_bayt(&o); S11 = ok_bayt(&o); PA4 = ok_bayt(&o); PB4 = ok_bayt(&o);
                uint64_t rmx = ok_vu(&o); RMAX = rmx > RCAP ? RCAP + 1 : (int)rmx;
                int32_t *q8[8] = {&RG, &RBETA, &RLIM, &IND_T, &LWINIT, &LR, &LR2, &NLR};
                for (int i = 0; i < 8; i++) { uint64_t u = ok_vu(&o); *q8[i] = u > 0xFFFFFFFFull ? INT32_MIN : zzc(u); }
                if (alt >= 1) {
                    YER = ok_bayt(&o); { uint64_t u = ok_vu(&o); OZ = u > OZ_HEPSI ? -1 : (int)u; }
                    for (int i = 0; i < NYE; i++) YR[i] = ok_bayt(&o);
                    HAR = ok_bayt(&o); HAR2 = ok_bayt(&o); GCR = ok_bayt(&o);
                    int *e9[9] = {&HAE[0], &HAE[1], &HAE[2], &HAE2[0], &HAE2[1], &HAE2[2], &GCE[0], &GCE[1], &GCE[2]};
                    for (int i = 0; i < 9; i++) { uint64_t u = ok_vu(&o); *e9[i] = u > 65536 ? -1 : (int)u; }
                }
                iyi = (tur == 'z' || tur == 'c') && ir <= 1 && mb <= 31;
            }
            iyi = iyi && !o.hata && ayar_gecerli() && build_tree(agac);
        }
        for (int k = 0; k < AKN && iyi; k++) {
            ahn[k] = ok_vu(&o); asn[k] = ahn[k] ? ok_vu(&o) : 0;
            iyi = !o.hata && ahn[k] <= 4 * boy + 64 && asn[k] <= (uint64_t)fsz && (!ikibit || asn[k] == ahn[k]);
        }
    }
    if (!iyi || o.hata) { fprintf(stderr, "bozuk ya da farkli surum dosya\n"); fclose(fi); return 1; }
    size_t gecici_uz = strlen(cik) + 8; char *gec = (char *)malloc(gecici_uz);
    if (!gec) { fprintf(stderr, "bellek yok\n"); return 1; }
    snprintf(gec, gecici_uz, "%s.vctmp", cik);
    Yazici y; memset(&y, 0, sizeof y); y.oz = 0xcbf29ce484222325ULL;
    y.b = (uint8_t *)malloc(1 << 20);
    y.f = fopen(gec, "wb");
    if (!y.b || !y.f) { fprintf(stderr, "yazilamadi: %s\n", gec); return 1; }
    uint8_t *seq = NULL;
    int tamam = 1;
    if (kip == 2) {                                /* olduğu gibi saklanmış */
        if (fseeko(fi, (int64_t)o.i, SEEK_SET)) tamam = 0;
        for (uint64_t i = 0; i < boy && tamam; i++) { int c = getc(fi); if (c == EOF) tamam = 0; else y_bayt(&y, c); }
    } else if (kip) {
        if (fseeko(fi, (int64_t)o.i, SEEK_SET)) tamam = 0;
        if (tamam && boy) {
            Metin *m = metin_yeni(boy);
            IB = NULL; ac_bas();
            for (uint64_t i = 0; i < boy; i++) y_bayt(&y, metin_coz(m));
            metin_sil(m);
        }
    } else {
        Ayr a; memset(&a, 0, sizeof a);
        a.n = n; a.son_nl = bayrak & 1; a.cr0 = bayrak >> 1 & 1;
        if (fseeko(fi, (int64_t)o.i, SEEK_SET)) tamam = 0;
        for (int k = 0; k < AKN && tamam; k++) {
            if (!ahn[k]) continue;
            uint8_t *sb = (uint8_t *)malloc(asn[k] ? asn[k] : 1);
            if (!sb) { fprintf(stderr, "bellek yok\n"); return 1; }
            if (fread(sb, 1, asn[k], fi) != asn[k]) tamam = 0;
            else if (ikibit) tb_ekle(&a.ak[k], sb, asn[k]);
            else if (!akis_ac(sb, asn[k], ahn[k], &a.ak[k])) tamam = 0;
            free(sb);
        }
        if (tamam && n && ikibit) {                /* 2 bit DNA akışı: dosyanın kalanı tam ceil(n/4) bayt olmalı */
            uint64_t pn = (n + 3) / 4;
            int64_t yer = (int64_t)ftello(fi);
            if (yer < 0 || (uint64_t)(fsz - yer) != pn) tamam = 0;
            enum { PB = 1 << 20 }; uint8_t *pb = tamam ? (uint8_t *)malloc(PB) : NULL;
            if (tamam && !pb) { fprintf(stderr, "bellek yok\n"); return 1; }
            if (tamam) seq = (uint8_t *)buyuk(n);
            for (uint64_t i = 0, kalan = pn; tamam && kalan;) {
                size_t m = kalan < PB ? (size_t)kalan : PB;
                if (fread(pb, 1, m, fi) != m) { tamam = 0; break; }
                for (size_t j = 0; j < m; j++, i += 4) {
                    const uint8_t x = pb[j];
                    if (i + 4 <= n) { seq[i] = x >> 6; seq[i + 1] = x >> 4 & 3; seq[i + 2] = x >> 2 & 3; seq[i + 3] = x & 3; }
                    else {                         /* son bayt: kullanılmayan bitler 0 olmalı */
                        for (uint64_t t = 0; t < 4; t++) {
                            const int v = x >> (6 - 2 * t) & 3;
                            if (i + t < n) seq[i + t] = (uint8_t)v; else if (v) tamam = 0;
                        }
                    }
                }
                kalan -= m;
            }
            free(pb);
        } else if (tamam && n) {
            if (!SESSIZ) fprintf(stderr, "VisionC %s | acma | %llu bayt, %llu baz | H=%d K=%d T=%d R=%d S=%d | plan %.2f GB\n", SURUM,
                                 (unsigned long long)boy, (unsigned long long)n, HBH, K2B, MTB, R1B, K2S, plan_bayt(n, rm, HBH, K2B, MTB, R1B) / 1e9);
            seq = (uint8_t *)buyuk(n);
            init(rm);
            IB = NULL; ac_bas();
            run(1, seq, n, ir, rm);
        }
        if (tamam) tamam = geri_kur(&a, seq, &y);
        for (int k = 0; k < AKN; k++) tb_bosalt(&a.ak[k]);
    }
    fclose(fi);
    y_bitir(&y);
    int yhata = y.hata | (fclose(y.f) != 0);
    free(y.b);
    temizle(seq);
    if (!tamam || yhata || y.top != boy || y.oz != oz) {
        remove(gec); free(gec);
        if (yhata) { fprintf(stderr, "yazma hatasi\n"); return 1; }
        fprintf(stderr, "DOGRULAMA HATASI: dosya bozuk (acilan icerik ozetle tutmuyor); cikti yazilmadi\n");
        return 2;
    }
    if (!gecici_bitir(gec, cik)) { free(gec); return 1; }
    free(gec);
    double t = simdi() - T0; long kb = tepe_kb();
    printf("SONUC mod=d surum=%s kip=%s boy=%llu n=%llu sure_s=%.1f tepe_MB=%.1f ozet=tamam\n", SURUM, kip == 2 ? "sakla" : kip ? "ham" : ikibit ? "2bit" : "dna",
           (unsigned long long)boy, (unsigned long long)n, t, kb / 1024.0);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) kullanim();
    char mod = argv[1][0];
    const char *agac = VAR_AGAC;
    int ir = 1, a = 2, elle = 0;
    uint64_t B = 0;
    while (a < argc && argv[a][0] == '-' && argv[a][1]) {
        char o = argv[a][1];
        if (o == 'q') { SESSIZ = 1; a++; continue; }
        if (o == 'E' && !argv[a][2]) { ESKI = 1; a++; continue; }
        if (o >= '0' && o <= '9' && !argv[a][2]) {
            if (o == '1' || o == '2') {
                fprintf(stderr, "seviye 1 ve 2 henuz hazir degil; en hizli: -0 (2 bit, desen aramaz), sonra -3\n"); return 1;
            }
            SEVIYE = o - '0'; a++; continue;
        }
        if (a + 1 >= argc) kullanim();
        const char *v = argv[a + 1];
        switch (o) {
            case 'M': B = boyut_coz(v); break;
            case 'H': HBH = atoi(v); elle = 1; break;
            case 'K': K2B = atoi(v); elle = 1; break;
            case 'T': MTB = atoi(v); elle = 1; break;
            case 'S': K2S = atoi(v); break;
            case 'a': agac = v; break;
            case 'i': ir = atoi(v); IR_ELLE = 1; break;
            default: kullanim();
        }
        a += 2;
    }
    if (argc - a != 2 || (mod != 'c' && mod != 'd') || argv[1][1]) kullanim();
    T0 = simdi();
    tablo_init();
    return mod == 'c' ? sikistir(argv[a], argv[a + 1], agac, ir, B, elle) : ac(argv[a], argv[a + 1]);
}
