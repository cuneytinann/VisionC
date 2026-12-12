#!/bin/bash
# VisionC taşınabilirlik ve sağlamlık testi (her sürümden önce "HEPSI TAMAM" demeli).
# 1) Her derleyici / bayrak / mimari varyantıyla aynı girdileri sıkıştırır; bütün .vc dosyaları referansla (gcc -O2)
#    bayt bayt aynı olmalı ve her varyant referans dosyaları doğru açmalı.
# 2) Sağlamlık: temizleyicili (UBSan+ASan) derlemeyle bulanık test (rastgele FASTA/ikili gidiş-dönüş + bozulmuş .vc).
# 3) Eski sürüm uyumu: -E -8 (v0.8 modeli) çıktıları arşivdeki v0.8 kaynağının (kod/visionc_v08.c), -8 çıktıları arşivdeki
#    v0.9 kaynağının (kod/visionc_v09.c) varsayılan çıktılarıyla bayt bayt aynı olmalı; eski açıcılar bu dosyaları açmalı.
# Kullanım: tasinabilirlik.sh visionc.c girdi_klasoru [is_klasoru]   (girdiler: girdi_uret.py)
# Gerekli (yoksa o varyant atlanır): gcc, clang, aarch64/s390x/i686/arm-linux-gnueabihf çapraz gcc, qemu-user, python3.
set -u
SRC=$(readlink -f "$1"); GD=$(readlink -f "$2"); W=${3:-/tmp/vc_tasinabilirlik}
BURASI=$(dirname "$(readlink -f "$0")")
rm -rf "$W"; mkdir -p "$W/bin" "$W/out"
VARYANT=(
"gcc_O0|gcc|-O0|"
"gcc_O2|gcc|-O2|"
"gcc_O3_native|gcc|-O3 -march=native|"
"gcc_Os|gcc|-Os|"
"gcc_O3_native_fastmath|gcc|-O3 -march=native -ffast-math -funroll-loops|"
"clang_O2|clang|-O2|"
"clang_O3_native_fastmath|clang|-O3 -march=native -ffast-math|"
"gcc_ubsan_asan|gcc|-O1 -g -fsanitize=undefined,address -fno-sanitize-recover=all|"
"arm64|aarch64-linux-gnu-gcc|-O2 -static|qemu-aarch64"
"s390x_buyuk_endian|s390x-linux-gnu-gcc|-O2 -static|qemu-s390x"
"i686_32bit|i686-linux-gnu-gcc|-O2 -static|qemu-i386"
"armhf_32bit|arm-linux-gnueabihf-gcc|-O2 -static|qemu-arm"
)
# ayar kümeleri: farklı kod yolları ve hız seviyeleri. "varsayilan", "eski_model" ve "seviye0" bütün girdilerde, diğerleri yalnız t5, t6, t8'de.
# Küçük tablolar (-H/-K/-T 18) qemu altında hız için; "otomatik_tablo" dizi boyuna göre seçimi dener.
KUCUK="-H 18 -K 18 -T 18 DNACM_R1B=18"
AYAR=(
"varsayilan|$KUCUK"
"otomatik_tablo|"
"kucuk_model|$KUCUK DNACM_NN=0 DNACM_MX=1 DNACM_SSE=0"
"tekrarsiz|$KUCUK DNACM_RM=0"
"zincir_agac_ir0|$KUCUK -a zincir:TACG -i 0"
"indelsiz_k2siz|$KUCUK DNACM_INDEL=0 DNACM_REPL=0 DNACM_K2=0 DNACM_PA=3 DNACM_PB=1 DNACM_RMAX=200"
"seviye3|-3"
"seviye0|-0"
"seviye5|-5"
"seviye9|-9"
"seviye8|$KUCUK -8"
"butce|-M 1.2G"
"eski_model|$KUCUK -E -8"
"rejim_ozel|$KUCUK DNACM_YER=1 DNACM_OZ=363 DNACM_YR=3,0,5,6,2 DNACM_HAR=4 DNACM_HAR2=2 DNACM_GCR=7 DNACM_HAE=3000,12000,30000 DNACM_HAE2=8000,8000,40000 DNACM_GCE=20000,26000,30000"
"rejim_alt|$KUCUK DNACM_OZ=148"
)
REF=gcc_O2
hata=0; ok_v=()
for v in "${VARYANT[@]}"; do
  IFS='|' read -r ad cc fl ko <<< "$v"
  if ! command -v $cc >/dev/null || { [ -n "$ko" ] && ! command -v $ko >/dev/null; }; then echo "ATLANDI  $ad (arac yok)"; continue; fi
  if $cc $fl -o "$W/bin/$ad" "$SRC" 2> "$W/bin/$ad.derleme"; then ok_v+=("$v"); else echo "DERLENEMEDI $ad"; cat "$W/bin/$ad.derleme"; hata=1; fi
done
kos() { local ko=$1; shift; if [ -n "$ko" ]; then timeout 3600 $ko "$@"; else timeout 3600 "$@"; fi; }
sikistir_hepsi() {   # $1 = varyant satırı
  IFS='|' read -r ad cc fl ko <<< "$1"
  for a in "${AYAR[@]}"; do
    IFS='|' read -r an ae <<< "$a"
    for f in "$GD"/*; do
      b=$(basename "$f")
      [ "$an" != varsayilan ] && [ "$an" != eski_model ] && [ "$an" != seviye0 ] && [[ "$b" != t5* && "$b" != t6* && "$b" != t8* ]] && continue
      mkdir -p "$W/out/$ad/$an"
      envs=(); args=()
      for t in $ae; do if [[ $t == DNACM_* ]]; then envs+=("$t"); else args+=("$t"); fi; done
      cmd=(timeout 3600); [ -n "$ko" ] && cmd+=("$ko")
      env "${envs[@]}" "${cmd[@]}" "$W/bin/$ad" c -q "${args[@]}" "$f" "$W/out/$ad/$an/$b.vc" > /dev/null \
        || echo "SIKISTIRMA HATASI $ad $an $b" >> "$W/hatalar"
    done
  done
}
i=0
for v in "${ok_v[@]}"; do sikistir_hepsi "$v" & i=$((i+1)); if [ $((i % 2)) -eq 0 ]; then wait; fi; done; wait
[ -f "$W/hatalar" ] && { cat "$W/hatalar"; hata=1; }
echo
printf "%-28s %-22s %-22s\n" varyant "sikistirma=referans" "referansi acma"
for v in "${ok_v[@]}"; do
  IFS='|' read -r ad cc fl ko <<< "$v"
  esit=0; fark=0; acik=0; yanlis=0
  for r in $(cd "$W/out/$REF" && find . -name '*.vc' | sort); do
    if cmp -s "$W/out/$REF/$r" "$W/out/$ad/$r"; then esit=$((esit+1)); else fark=$((fark+1)); echo "  FARK: $ad $r" >> "$W/farklar"; fi
    b=$(basename "$r" .vc)
    rm -f "$W/out/geri_$ad"
    if kos "$ko" "$W/bin/$ad" d -q "$W/out/$REF/$r" "$W/out/geri_$ad" > /dev/null 2>&1 && cmp -s "$W/out/geri_$ad" "$GD/$b"; then
      acik=$((acik+1)); else yanlis=$((yanlis+1)); echo "  ACMA YANLIS: $ad $r" >> "$W/farklar"; fi
  done
  printf "%-28s %-22s %-22s\n" "$ad" "$esit esit, $fark farkli" "$acik dogru, $yanlis yanlis"
  { [ $fark -gt 0 ] || [ $yanlis -gt 0 ]; } && hata=1
done
[ -f "$W/farklar" ] && head -20 "$W/farklar"
ESKI=${ESKI_KAYNAK:-$BURASI/../visionc_v08.c}
echo; echo "Eski surum uyumu (-E ciktisi = $(basename "$ESKI") ciktisi):"
if [ -f "$ESKI" ] && gcc -O2 -o "$W/bin/eski_v08" "$ESKI" 2> "$W/bin/eski_v08.derleme"; then
  ayni=0; ayri=0; geri=0
  for f in "$GD"/*; do
    b=$(basename "$f")
    if DNACM_R1B=18 "$W/bin/eski_v08" c -q -H 18 -K 18 -T 18 "$f" "$W/out/eski_v08.vc" > /dev/null 2>&1 && cmp -s "$W/out/eski_v08.vc" "$W/out/$REF/eski_model/$b.vc"; then ayni=$((ayni+1)); else ayri=$((ayri+1)); echo "  ESKI FARK: $b"; fi
    rm -f "$W/out/geri_eski"
    # v0.8 açıcısı -E dosyasını açabilmeli
    if "$W/bin/eski_v08" d -q "$W/out/$REF/eski_model/$b.vc" "$W/out/geri_eski" > /dev/null 2>&1 && cmp -s "$W/out/geri_eski" "$f"; then geri=$((geri+1)); fi
  done
  echo "  v0.8 ile ayni: $ayni, farkli: $ayri; v0.8'in actigi -E dosyasi: $geri"
  { [ $ayri -gt 0 ] || [ $geri -ne $((ayni+ayri)) ]; } && hata=1
else echo "  ESKI KAYNAK DERLENEMEDI ya da yok: $ESKI"; hata=1; fi
ESKI9=${ESKI9_KAYNAK:-$BURASI/../visionc_v09.c}
echo "Eski surum uyumu (-8 ciktisi = $(basename "$ESKI9") varsayilan ciktisi):"
if [ -f "$ESKI9" ] && gcc -O2 -o "$W/bin/eski_v09" "$ESKI9" 2> "$W/bin/eski_v09.derleme"; then
  ayni=0; ayri=0; geri=0
  for f in "$GD"/t5* "$GD"/t6* "$GD"/t8*; do
    b=$(basename "$f")
    if DNACM_R1B=18 "$W/bin/eski_v09" c -q -H 18 -K 18 -T 18 "$f" "$W/out/eski_v09.vc" > /dev/null 2>&1 && cmp -s "$W/out/eski_v09.vc" "$W/out/$REF/seviye8/$b.vc"; then ayni=$((ayni+1)); else ayri=$((ayri+1)); echo "  ESKI FARK: $b"; fi
    rm -f "$W/out/geri_eski"
    if "$W/bin/eski_v09" d -q "$W/out/$REF/seviye8/$b.vc" "$W/out/geri_eski" > /dev/null 2>&1 && cmp -s "$W/out/geri_eski" "$f"; then geri=$((geri+1)); fi
  done
  echo "  v0.9 ile ayni: $ayni, farkli: $ayri; v0.9'un actigi -8 dosyasi: $geri"
  { [ $ayri -gt 0 ] || [ $geri -ne $((ayni+ayri)) ]; } && hata=1
else echo "  ESKI KAYNAK DERLENEMEDI ya da yok: $ESKI9"; hata=1; fi
S="$W/bin/gcc_ubsan_asan"; [ -x "$S" ] || S="$W/bin/$REF"
echo; echo "Saglamlik ($(basename "$S")):"
if python3 -I "$BURASI/bulanik.py" "$S" 300 7; then :; else hata=1; fi
echo; if [ $hata -eq 0 ]; then echo "SONUC: HEPSI TAMAM (${#ok_v[@]} varyant)"; else echo "SONUC: HATA VAR"; fi
exit $hata
