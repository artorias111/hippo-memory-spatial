import hashlib
import urllib.request

from hippo_memory_spatial.config import RAW_DIR, REPO_ROOT

CHECKSUMS = REPO_ROOT / "metadata" / "checksums.tsv"

GEO_DIR = RAW_DIR / "geo"
SERIES_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223066/suppl"
SAMPLE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6939nnn"

SERIES_FILES = [
    "GSE223066_split-pipe_outputs.tar.gz",
    "GSE223066_tximport-counts_learning1.txt.gz",
]

VISIUM_FILES = [
    ("GSM6939154", "Sample1SOR"),
    ("GSM6939155", "Sample2SOR"),
    ("GSM6939156", "Sample3SOR"),
    ("GSM6939157", "Sample4SOR"),
    ("GSM6939158", "Sample5HC"),
    ("GSM6939159", "Sample6HC"),
    ("GSM6939160", "Sample7HC"),
    ("GSM6939161", "Sample8HC"),
    ("GSM6939162", "Sample9HC"),
    ("GSM6939163", "Sample10SOR"),
    ("GSM6939164", "Sample13HC"),
    ("GSM6939165", "Sample14SOR"),
    ("GSM6939166", "Sample15HC"),
    ("GSM6939167", "Sample16SOR"),
]


def file_list():
    files = []
    for name in SERIES_FILES:
        files.append((f"{SERIES_URL}/{name}", name))
    for gsm, sample in VISIUM_FILES:
        name = f"{gsm}_{sample}.tar.gz"
        files.append((f"{SAMPLE_URL}/{gsm}/suppl/{name}", name))
    return files


def download(url, path):
    if path.exists():
        print(f"skip  {path.name}")
        return
    print(f"get   {path.name}")
    part = path.with_name(path.name + ".part")
    urllib.request.urlretrieve(url, part)
    part.rename(path)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()

def check_or_write_checksums(files):
    hashes = {name: sha256(GEO_DIR / name) for _, name in files}
    if not CHECKSUMS.exists():
        with open(CHECKSUMS, "w") as f:
            f.write("file\tsha256\n")
            f.writelines(f"{name}\t{h}\n" for name, h in hashes.items())
        print(f"wrote {CHECKSUMS}")
        return
    expected = {}
    with open(CHECKSUMS) as f:
        next(f)
        for line in f:
            name, h = line.rstrip("\n").split("\t")
            expected[name] = h
    bad = [name for name, h in hashes.items() if expected.get(name) != h]
    if bad:
        raise SystemExit(f"checksum mismatch or missing: {bad}")
    print("all checksums match")


def main():
    GEO_DIR.mkdir(parents=True, exist_ok=True)
    files = file_list()
    for url, name in files:
        download(url, GEO_DIR / name)
    check_or_write_checksums(files)


if __name__ == "__main__":
    main()
