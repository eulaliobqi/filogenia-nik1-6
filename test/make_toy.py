import csv, random
random.seed(1)
AA = "ACDEFGHIKLMNPQRSTVWY"
rs = lambda n: "".join(random.choice(AA) for _ in range(n))
A = "Arabidopsis_thaliana|"
nik = ("(((" + A + "NIK1_CIK5:0.1," + A + "NIK2_CIK6:0.1):0.1,Solanum_lycopersicum|n12:0.1,Oryza_sativa|n12:0.1):0.1,"
       "(" + A + "NIK3_CIK1:0.1,Solanum_lycopersicum|n3:0.1,Oryza_sativa|n3:0.1):0.1,"
       "(" + A + "NIK4_CIK4:0.1,Solanum_lycopersicum|n4:0.1,Oryza_sativa|n4:0.1):0.1,"
       "((" + A + "NIK5_CIK2:0.1," + A + "NIK6_CIK3:0.1):0.1,Solanum_lycopersicum|n56:0.1,Oryza_sativa|n56:0.1):0.1,"
       "Marchantia_polymorpha|MpCIK:0.2):0.2")
serk = ("((" + A + "SERK1:0.1," + A + "SERK2:0.1):0.1,(" + A + "SERK3_BAK1:0.1," + A + "SERK4_BKK1:0.1):0.1,"
        + A + "SERK5:0.1,Solanum_lycopersicum|s1:0.1,Oryza_sativa|s1:0.1,Marchantia_polymorpha|MpSERK:0.2,"
        "Oryza_sativa|longone:3.0):0.2")
far = "(" + A + "BRI1:0.5," + A + "FLS2:0.5," + A + "HAESA:0.5," + A + "ERECTA:0.5," + A + "CLV1:0.5):0.3"
nwk = f"({far},{nik},{serk});"
open("toy_broad.nwk", "w").write(nwk)
import re
leaves = re.findall(r"([A-Za-z_]+\|[A-Za-z0-9_]+):", nwk)
assert len(leaves) == len(set(leaves)), "duplicado"
open("toy_all.faa", "w").write("".join(f">{l}\n{rs(300)}\n" for l in leaves))
print(len(leaves), "folhas")
