"""Compare make-pin CalcMass with Comet's calc_neutral_pep_mass, per PSM.

Usage: python3 -I compare_masses.py <subset.pep.xml> <make-pin.pin>
Prints a count of (Comet mass - pin CalcMass), rounded to 0.01 Da, and
the first PSMs that aren't off by just the proton (-1.007 Da).
"""
import sys,re,collections
x=open(sys.argv[1]).read()
ref={}
for q in re.findall(r"<spectrum_query .*?</spectrum_query>", x, re.S):
    sc=int(re.search(r'start_scan="(\d+)"',q).group(1)); z=re.search(r'assumed_charge="(\d+)"',q).group(1)
    h=re.search(r'<search_hit [^>]*>',q)
    if not h: continue
    m=re.search(r'calc_neutral_pep_mass="([\d.]+)"',h.group(0))
    mi=re.search(r'modified_peptide="([^"]*)"',q)
    ref[(sc,z)]=(float(m.group(1)), mi.group(1) if mi else "")
c=collections.Counter(); ex=[]
for line in open(sys.argv[2]).readlines()[1:]:
    f=line.rstrip("\n").split("\t")
    z=[i for i in range(14,18) if f[i]=="1"]; z=str(z[0]-13) if z else "?"
    key=(int(f[3]),z)
    if key not in ref: continue
    d=round(ref[key][0]-float(f[6]),2); c[d]+=1
    if abs(d+1.007)>0.1 and len(ex)<3: ex.append((key,ref[key],f[6],f[-2]))
print("PSMs compared: %d of %d in the pepXML" % (sum(c.values()), len(ref)))
print("Comet mass - CalcMass:", c.most_common()); print(*ex,sep="\n")
