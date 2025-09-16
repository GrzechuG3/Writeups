
# 07CTF Not a backdoor — CTF Crypto Write‑Up

## TL;DR
A classic Dual_EC-style backdoor is present with a small discrete log parameter `d` (`D = 32`). Given curve points `P` and `Q`, `d` is computed via BSGS. Using the `observed` stream — each entry encoding **30 bytes** of the previous output plus **2 bytes** of the next — it is possible to reconstruct the missing two bytes of `x(R1)`, lift to curve points, verify with the next observation, recover the internal state, generate outputs up to the 6th round, and use the **first 16 bytes of the 30‑byte last output** as the AES‑CBC key to decrypt the flag.

For the provided instance, BSGS returns `d = 923953448`. The final solver is included below with detailed comments.

---

## Challenge Facts (from the provided files)
- `challenge.json` contains curve points `P`, `Q`, an array `observed` (5 blobs), and base64‑encoded `ciphertext` + `iv`.
- The generator uses NIST P‑256 (`secp256r1`).
- Output truncation: `OUT_BYTES = 30` — the **LSB 30 bytes** of `x(s⋅Q)` are emitted each round.
- Rounds: `ROUNDS = 6` total.
- AES key: the first 16 bytes of the **6th** output’s 30‑byte slice; AES mode is CBC with the provided IV.

---

## Dual_EC Recap (relevant parts)
The backdoored Dual_EC PRNG keeps an internal scalar `s_i` over the curve group. Each round:
1. Compute `r_i = x(s_i⋅Q)` and **output** `out_i = LSB_30(r_i)`.
2. Update the seed to the next: `s_{i+1} = x(s_i⋅P)`.

With a trapdoor `d` such that `d⋅Q = P`:
```
d⋅(s_i⋅Q) = s_i⋅(d⋅Q) = s_i⋅P
x(d⋅(s_i⋅Q)) = x(s_i⋅P) = s_{i+1}.
```
Therefore, reconstructing the full `x(s_i⋅Q)` from the truncated output permits advancing the internal state.

---

## What `observed` Encodes
For `OUT_BYTES = 30`, let `shift = 8*(OUT_BYTES-2) = 224`:
```
observed[i] = (out_i << 16) | (out_{i+1} >> shift)
```
Each 32‑byte blob contains:
- 30 bytes from `out_i` (LSB 30 bytes of `r_i`), and
- the top 2 bytes of the next 30‑byte slice `out_{i+1}`.

From `observed[0]`, the **low 30 bytes** of `x(R1)` (denoted `bits1`) are known and **two high bytes** of `out_2` (derived from `x(R2)` after slicing to 30 bytes). The two **missing** bytes of `x(R1)` are its most significant 2 bytes.

---

## Solution Outline
1. **Compute `d`** in `d⋅Q = P` via BSGS with a bound of `2^32` (~`2^16` work).
2. **Brute‑force the missing 2 bytes** of `x(R1)`:
   - For each candidate `top16` in `[0..65535]`, set `x1 = (top16 << (8*30)) | bits1`.
   - Lift `x1` to one or two curve points `R1` by solving `y^2 = x^3 + ax + b (mod p)` using Tonelli–Shanks.
   - For each `R1`, compute `s2 = x(d⋅R1)` (since `d⋅R1 = s1⋅P` and `x(s1⋅P) = s2`).
   - Predict `r2 = x(s2⋅Q)`, slice to 30 bytes, and check against the two top bytes embedded in `observed[0]`. Also verify `observed[1]` to eliminate false positives.
3. **Simulate exactly 5 outputs** (`r2..r6`) from `s2`; verify all `observed[0..4]`.
4. **Form the AES key** from `r6`: take the first 16 bytes of its 30‑byte slice; decrypt the ciphertext using the provided IV (AES‑CBC / PKCS#7).

---

## Pitfalls and Fixes
- **Direction of packing:** `observed[0]` carries 30B of `r1` and 2B of `r2`. Reconstruction should target `R1` (full `x`) and jump to `s2` using the trapdoor, then verify forward.
- **Round indexing:** Starting from `s2`, generate **5** outputs (`r2..r6`). Using `r7` (six outputs from `s2`) yields an incorrect AES key.
- **Verification:** Compare predicted `observed[i]` for all `i` before decrypting to prevent silent mismatches due to endianness or slicing errors.

---

## Final Solver (Python, documented)

```python
# solve_dual_ec_final.py
# Dual_EC backdoor solver (P-256, D=32, OUT_BYTES=30, ROUNDS=6)
# pip install fastecdsa pycryptodome

import json, base64, math, sys
from typing import List, Optional, Tuple
from Crypto.Cipher import AES
from Crypto.Util.Padding import unpad
from fastecdsa.curve import P256
from fastecdsa.point import Point

OUT_BYTES = 30
ROUNDS    = 6
MODP      = P256.p

# ---------------------- Finite-field helpers ----------------------
def legendre(n, p):
    """Return the Legendre symbol (n|p)."""
    return pow(n, (p-1)//2, p)

def modsqrt(n, p):
    """Tonelli-Shanks modular square root; returns y with y^2 = n (mod p) or None."""
    n %= p
    if n == 0:
        return 0
    if p % 4 == 3:
        r = pow(n, (p+1)//4, p)
        return r if (r*r) % p == n else None
    if legendre(n, p) == p-1:
        return None
    # write p-1 = q*2^s
    q = p-1
    s = 0
    while q % 2 == 0:
        q//=2
        s+=1
    # find a quadratic non-residue z
    z = 2
    while legendre(z, p) != p-1:
        z += 1
    c = pow(z, q, p)
    x = pow(n, (q+1)//2, p)
    t = pow(n, q, p)
    m = s
    while t != 1:
        i, t2i = 1, (t*t) % p
        while i < m and t2i != 1:
            t2i = (t2i*t2i) % p
            i += 1
        b = pow(c, 1 << (m-i-1), p)
        x = (x*b) % p
        c = (b*b) % p
        t = (t*c) % p
        m = i
    return x if (x*x) % p == n else None

def lift_x_to_points(x: int) -> List[Point]:
    """Lift an x-coordinate to 1-2 curve points on P-256 (both y signs)."""
    if not (0 <= x < MODP):
        return []
    rhs = (pow(x,3,MODP) + P256.a*x + P256.b) % MODP
    y = modsqrt(rhs, MODP)
    if y is None:
        return []
    y2 = (-y) % MODP
    return [Point(x, y, curve=P256)] if y == y2 else [Point(x, y, curve=P256), Point(x, y2, curve=P256)]

# ---------------------- Discrete log (small) ----------------------
def bsgs_small_d(Pt: Point, Qt: Point, N: int = 1 << 32) -> int:
    """Solve for d in d*Q = P with a BSGS bound of N (here N=2^32)."""
    m = int(math.isqrt(N)) + 1  # ~65536
    # baby steps: store j*Q (j=1..m-1)
    baby = {}
    cur = Point(Qt.x, Qt.y, curve=P256)
    baby[(cur.x, cur.y)] = 1
    for j in range(2, m):
        cur = cur + Qt
        baby[(cur.x, cur.y)] = j
    # giant steps: P - i*m*Q
    mQ = m * Qt
    neg_mQ = -mQ
    cur = Pt
    for i in range(m + 1):
        j = baby.get((cur.x, cur.y))
        if j is not None:
            d = i*m + j
            if d < N:
                return d
        cur = cur + neg_mQ
    # j=0 corner case (i*m*Q == P)
    cur = Pt
    for i in range(m + 1):
        if cur == Point.IDENTITY_ELEMENT:
            d = i*m
            if d < N:
                return d
        cur = cur + neg_mQ
    raise ValueError("d not found < 2^32")

# ---------------------- Observed packing helpers ----------------------
def bytes30_from_x(x_full: int) -> bytes:
    """Take the least-significant 30 bytes from a 32-byte x-coordinate."""
    return x_full.to_bytes(32, "big")[-OUT_BYTES:]

def top2_from_bits(bits: int) -> int:
    """Return the top 2 bytes of a 30-byte slice (used by observed packing)."""
    return (bits >> (8*(OUT_BYTES - 2))) & 0xFFFF

# ---------------------- State recovery ----------------------
def try_recover_s2_and_outputs(Pt: Point, Qt: Point, d: int, observed_hex: List[str]) -> Optional[Tuple[int, list]]:
    """
    Reconstruct s2 and outputs r2..r6.
    observed[i] = (out_i << 16) | (out_{i+1} >> (8*(OUT_BYTES-2))),
    where out_i = LSB30(x(s_i*Q)).
    """
    obs = [int.from_bytes(bytes.fromhex(h), 'big') for h in observed_hex]
    bits1 = obs[0] >> 16         # 30B from out_1
    tgt2  = obs[0] & 0xFFFF      # top 2 bytes from out_2

    for top16 in range(1 << 16):
        x1 = (top16 << (8*OUT_BYTES)) | bits1  # full x(R1)
        if x1 >= MODP:
            continue
        for R1 in lift_x_to_points(x1):
            s = (d * R1).x  # s2
            outs = []
            for _ in range(ROUNDS - 1):  # produce r2..r6 (5 outputs)
                r_full = (s * Qt).x
                r_bits = int.from_bytes(bytes30_from_x(r_full), 'big')
                outs.append(r_bits)
                s = (s * Pt).x
            # check all observed
            if top2_from_bits(outs[0]) != tgt2:
                continue
            ok = True
            for i in range(1, len(observed_hex)):
                left  = outs[i-1]
                right = outs[i]
                calc = (left << 16) | (right >> (8*(OUT_BYTES-2)))
                if calc.to_bytes(32,'big') != bytes.fromhex(observed_hex[i]):
                    ok = False
                    break
            if ok:
                return ((d * R1).x, outs)  # (s2, [r2..r6])
    return None

# ---------------------- Entry point ----------------------
def main():
    path = "challenge.json" if len(sys.argv) < 2 else sys.argv[1]
    with open(path, "r") as f:
        chal = json.load(f)

    Pt = Point(int(chal["P"]["x"], 16), int(chal["P"]["y"], 16), curve=P256)
    Qt = Point(int(chal["Q"]["x"], 16), int(chal["Q"]["y"], 16), curve=P256)
    observed = chal["observed"]
    ct = base64.b64decode(chal["ciphertext"])
    iv = base64.b64decode(chal["iv"])

    print("[*] Solving d from d·Q = P ...")
    d = bsgs_small_d(Pt, Qt, 1 << 32)
    print(f"[+] d = {d}")

    print("[*] Recovering s2 and r2..r6 from observed...")
    rec = try_recover_s2_and_outputs(Pt, Qt, d, observed)
    if rec is None:
        raise RuntimeError("Failed to reconstruct state (s2). Check observed/parameters.")
    s2, r2_to_r6 = rec
    print(f"[+] s2 = {hex(s2)}")

    # key = first 16 bytes from r6 (30-byte slice)
    r6 = r2_to_r6[-1]
    key = r6.to_bytes(OUT_BYTES, "big")[:16]
    print(f"[+] key = {key.hex()}")
    print(f"[+] iv  = {iv.hex()}")

    pt = unpad(AES.new(key, AES.MODE_CBC, iv).decrypt(ct), AES.block_size)
    try:
        print("[+] FLAG =", pt.decode())
    except UnicodeDecodeError:
        print("[+] FLAG (raw) =", pt.hex())

if __name__ == "__main__":
    main()
```

---

## How to Run
```bash
pip install fastecdsa pycryptodome
python3 solve_dual_ec_final.py challenge.json
```

---

## Complexity & Performance
- BSGS with a `2^32` bound costs ~`2^16` steps and finishes quickly on a typical laptop.
- Reconstructing `R1` explores at most `2^16` candidates × up to 2 `y` signs, with early pruning via `observed[0]` and `observed[1]`. Overall runtime is small (sub‑second to a few seconds, depending on hardware).

---

## Closing Notes
- Key sources of error: endianness, whether the kept 30 bytes are LSB or MSB, and round indexing (`r6` vs `r7`). Verifying all `observed[i]` prior to decryption prevents silent mistakes.
- With `D = 32`, the trapdoor is intentionally tiny; such structure is catastrophic in production RNGs and exemplifies the historical concerns around Dual_EC_DRBG.
