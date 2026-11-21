"""Regenerate transparent Lean certificate declarations from rational zero brackets."""
from fractions import Fraction
from pathlib import Path
from math import isqrt
import hashlib
import json
import sys

Q, S = 10**10, 10**17
B = 6 * Q
CHUNK, CHUNKS_PER_PART = 96, 16
root = Path(__file__).resolve().parent
out = root / "Dyadic" / "Data"
out.mkdir(parents=True, exist_ok=True)

def write(name, body):
    (out / (name + ".lean")).write_text(body, encoding="utf-8", newline="\n")

def literal(c):
    return f"⟨{c[0]}, {c[1]}⟩"

def list_literal(cells):
    return "[" + ", ".join(map(literal, cells)) + "]"

def name(kind, index):
    return f"{kind}{index:03d}"

def module_header(imports):
    return "".join(f"import {v}\n" for v in imports) + "\nset_option maxRecDepth 16384\nset_option maxHeartbeats 0\n\nnamespace Dyadic.Certificate\nopen Dyadic\n\n"

def cert_file(path):
    source = Path(path)
    rows = []
    for line in source.read_text(encoding="ascii").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        index, ball = line.split("\t")
        if int(index) != len(rows) + 1:
            raise ValueError("Ordinate indexing is not consecutive")
        midpoint = Fraction(ball.split()[0].lstrip("["))
        lo = (midpoint.numerator * Q) // midpoint.denominator - 1
        if lo >= 20000 * Q:
            break
        w = isqrt((4*S*S*Q*Q - 1) // (4*lo*lo + Q*Q)) + 1
        rows.append((lo,w))
    assert len(rows) == 22491
    chunks = [rows[i:i+CHUNK] for i in range(0,len(rows),CHUNK)]
    states = module_header(["Dyadic.Exact"]) + "def gate000 : State := initial\n"
    parts = []
    active, last, mass, count, pairs = [], 0, 0, 0, 0
    for k, chunk in enumerate(chunks):
        part_index = k // CHUNKS_PER_PART
        if len(parts) == part_index:
            parts.append(module_header(["Dyadic.Data.States"]))
        for lo,w in chunk:
            assert last+3 < lo and 4*S*S*Q*Q <= w*w*(4*lo*lo + Q*Q)
            active = [(l,u) for l,u in active if lo < B+l+3]
            off = sum(u*(B+l+3-lo) for l,u in active)
            mass += 2*B*w*w + 4*w*off
            pairs += len(active)
            active.insert(0,(lo,w))
            last, count = lo, count+1
        current, nxt = name("gate",k), name("gate",k+1)
        states += f"def {nxt} : State := ⟨{list_literal(active)}, {last}, {mass}, {count}, {pairs}, true⟩\n"
        rn, check = name("rows",k), name("check",k)
        parts[-1] += f"def {rn} : List Cell :=\n  {list_literal(chunk)}\n\ntheorem {check} : scan {current} {rn} = {nxt} := by decide\n\n"
    write("States", states+"\nend Dyadic.Certificate\n")
    for j, content in enumerate(parts):
        a, e = j*CHUNKS_PER_PART, min((j+1)*CHUNKS_PER_PART,len(chunks))
        seq = " ++ ".join(name("rows", k) for k in range(a,e))
        df, proof = name("part",j), name("checkPart",j)
        lemmas = ", ".join(name("check",k) for k in range(a,e))
        content += f"def {df} := {seq}\n\ntheorem {proof} : scan {name('gate',a)} {df} = {name('gate',e)} := by\n  simp only [{df}, scan_append, {lemmas}]\n\nend Dyadic.Certificate\n"
        write(name("Part",j),content)
    all_src=module_header(["Dyadic.Data."+name("Part",j) for j in range(len(parts))])
    seq = " ++ ".join(name("part",j) for j in range(len(parts)))
    lemmas = ", ".join(name("checkPart",j) for j in range(len(parts)))
    final_gate = name("gate",len(chunks))
    all_src += f"def rows : List Cell := {seq}\n\ndef finalState : State := {final_gate}\n\ntheorem checked : scan initial rows = finalState := by\n  change scan gate000 rows = {final_gate}\n  simp only [rows, scan_append, {lemmas}]\n"
    all_src += f"\ntheorem valid : finalState.valid = true := rfl\ntheorem count : finalState.count = 22491 := rfl\ntheorem pairs : finalState.pairs = {pairs} := rfl\ntheorem mass : finalState.mass = {mass} := rfl\n"
    # Rational 27*pi/20 is bounded using mathlib's pi_lt_d20, rounded up here.
    all_src += "\ntheorem decimalHead : 42411500824 * finalState.mass * 1000000000 < 428238013 * 10000000000 * (B*S^2) := by decide\n\nend Dyadic.Certificate\n"
    write("All",all_src)
    print(json.dumps({"rows":count,"pairs":pairs,"mass":str(mass),"denominator":str(B*S*S),
          "source_sha256":hashlib.sha256(source.read_bytes()).hexdigest()},indent=2))

if __name__ == "__main__":
    cert_file(sys.argv[1])
