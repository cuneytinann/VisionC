"""FASTA -> sadece ACGT akışı (.seq) + yan bilgi özeti (N blokları, küçük harf maskesi, diğer harfler).

Kullanım: python3 -I prep.py girdi.fasta[.gz] cikti.seq
"""
import sys, re, json, gzip

src, dst = sys.argv[1], sys.argv[2]
raw = []
with (gzip.open(src, 'rb') if src.endswith('.gz') else open(src, 'rb')) as f:
    for line in f:
        if line.startswith(b'>'):
            continue
        raw.append(line.strip())
s = b''.join(raw).decode('ascii')

total = len(s)
upper = s.upper()
n_count = upper.count('N')
acgt = re.sub(r'[^ACGT]', '', upper)
other = total - n_count - len(acgt)
n_blocks = len(re.findall(r'[Nn]+', s))
mask_blocks = len(re.findall(r'[acgtn]+', s))
lower = sum(1 for c in s if c.islower())

with open(dst, 'w') as f:
    f.write(acgt)

info = dict(file=src.split('/')[-1], total=total, acgt=len(acgt), N=n_count, other_iupac=other,
            N_blocks=n_blocks, lowercase=lower, mask_blocks=mask_blocks,
            sidecar_bytes_2bit_style=8 * (n_blocks + mask_blocks))
print(json.dumps(info))
