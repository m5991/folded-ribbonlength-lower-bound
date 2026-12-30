# Test of the checkers: every program for MOEBIUS.md must reject a damaged claim.   python3 checks/moebius_broken.py
# Each line: program, text that is replaced, wrong text. The damaged copy must end with an error.
import subprocess, sys, tempfile, os
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [
    ("moebius_constants.py", 'Q("0.3938")', 'Q("0.3939")'), ("moebius_constants.py", 'Q("1.7676")', 'Q("1.7677")'),
    ("moebius_constants2.py", 'Q("0.4489")', 'Q("0.4490")'), ("moebius_constants2.py", 'Q("1.795")', 'Q("1.796")'),
    ("moebius_constants2.py", 'al = Q(19, 4)', 'al = Q(18, 4)'), ("moebius_constants2.py", 'mu = Q(7, 25)', 'mu = Q(13, 50)'), ("moebius_constants2.py", 'gam = Q(13, 400)', 'gam = Q(12, 400)'),
    ("moebius_second_check.py", '"0.0249", "0.4489")', '"0.0249", "0.4490")'), ("moebius_second_check.py", '(-19,4),(15,2)', '(-18,4),(15,2)'), ("moebius_second_check.py", '(13,400), (309,500)', '(12,400), (309,500)'),
    ("moebius_second_check.py", '"0.092", "0.3938")', '"0.092", "0.3939")')]
bad = 0
for prog, old, new in CASES:
    text = open(os.path.join(HERE, prog)).read()
    if old not in text: print("NOT FOUND", prog, old); bad += 1; continue
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f: f.write(text.replace(old, new))
    r = subprocess.run([sys.executable, f.name], capture_output=True, text=True); os.unlink(f.name)
    ok = r.returncode != 0 and ("FAIL" in r.stdout or "AssertionError" in r.stderr)
    bad += not ok; print("rejected" if ok else "ACCEPTED (bad)", prog, old, "->", new)
print("ALL DAMAGED COPIES REJECTED" if bad == 0 else "%d PROBLEMS" % bad); sys.exit(bad > 0)
