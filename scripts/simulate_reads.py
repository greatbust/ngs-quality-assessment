"""Make small SIMULATED single-end FASTQ files, each with a known defect."""
import gzip, random
from pathlib import Path

N, L = 20000, 100
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
SAMPLES = {"S1_good":{}, "S2_good":{}, "S3_low3prime":{"drop":22},
           "S4_adapter":{"adapter":0.35}, "S5_duplicated":{"dup":0.6},
           "S6_contaminated":{"contam":0.25}}

def seq(n, gc):
    return "".join(random.choices("GCAT", [gc/2, gc/2, (1-gc)/2, (1-gc)/2], k=n))

def main(out="data"):
    random.seed(42)
    genome = seq(2_000_000, 0.42)
    other = seq(500_000, 0.68)   # stands in for a foreign organism
    for name, p in SAMPLES.items():
        pool = []
        with gzip.open(Path(out)/f"{name}.fastq.gz", "wt", compresslevel=4) as fh:
            for i in range(N):
                if pool and random.random() < p.get("dup", 0):
                    read = random.choice(pool)
                else:
                    src = other if random.random() < p.get("contam", 0) else genome
                    s = random.randrange(len(src)-L)
                    read = src[s:s+L]
                    if len(pool) < 500: pool.append(read)
                if random.random() < p.get("adapter", 0):
                    cut = random.randint(40, 85)
                    read = (read[:cut] + ADAPTER + seq(L, 0.5))[:L]
                drop = p.get("drop", 4)
                qual = "".join(chr(33 + max(2, min(40, round(random.gauss(36-drop*(j/L)**2, 2+drop*j/L/4)))))
                               for j in range(L))
                fh.write(f"@{name}_{i}\n{read}\n+\n{qual}\n")

if __name__ == "__main__":
    main()
