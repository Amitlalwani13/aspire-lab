"""ASPIRE Lab bioinformatics API.

Optional command-line dependencies:
  MAFFT (mafft), DSSP (mkdssp), US-align (USalign), Foldseek (foldseek)
Environment:
  ALLOWED_ORIGINS=https://YOUR-USER.github.io,https://YOUR-DOMAIN
  FOLDSEEK_DB=/absolute/path/to/foldseek/database
  MAX_UPLOAD_MB=30
"""
from __future__ import annotations
import io, os, re, time, shutil, tempfile, subprocess, xml.etree.ElementTree as ET
from pathlib import Path
from typing import Optional
import requests
from fastapi import FastAPI, UploadFile, File, Form, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field

APP_VERSION = "1.0.0"
MAX_UPLOAD = int(os.getenv("MAX_UPLOAD_MB", "30")) * 1024 * 1024
AA = set("ACDEFGHIKLMNPQRSTVWYBXZJUO*")
app = FastAPI(title="ASPIRE Lab Bioinformatics API", version=APP_VERSION,
              description="Reproducible sequence and structural bioinformatics services.")
origins = [x.strip() for x in os.getenv("ALLOWED_ORIGINS", "*").split(",") if x.strip()]
app.add_middleware(CORSMiddleware, allow_origins=origins, allow_credentials=False,
                   allow_methods=["GET", "POST", "OPTIONS"], allow_headers=["*"])

class SequenceRequest(BaseModel):
    sequence: str = Field(min_length=10, max_length=5000)
    database: str = "nr"
    program: str = "blastp"
    expect: float = 0.001
    hitlist_size: int = 25

class PredictRequest(BaseModel):
    sequence: str = Field(min_length=20, max_length=400)

class MSARequest(BaseModel):
    fasta: str = Field(min_length=20, max_length=200000)
    algorithm: str = "auto"

def clean_sequence(s: str) -> str:
    s = re.sub(r">[^\n]*", "", s)
    s = re.sub(r"\s+", "", s).upper()
    if not s or any(c not in AA for c in s):
        raise HTTPException(422, "Sequence contains invalid amino-acid characters. Use standard one-letter protein codes.")
    return s

def parse_fasta(text: str):
    records=[]; name=None; seq=[]
    for line in text.splitlines():
        line=line.strip()
        if not line: continue
        if line.startswith(">"):
            if name is not None: records.append((name, clean_sequence("".join(seq))))
            name=line[1:].strip()[:120] or f"sequence_{len(records)+1}"; seq=[]
        else:
            if name is None: name=f"sequence_{len(records)+1}"
            seq.append(line)
    if name is not None: records.append((name, clean_sequence("".join(seq))))
    if not records: raise HTTPException(422,"No FASTA records found.")
    if len(records)>100: raise HTTPException(422,"Maximum 100 sequences per MSA request.")
    return records

def executable(name: str):
    p=shutil.which(name)
    if not p: raise HTTPException(503, f"Required program '{name}' is not installed on the backend host.")
    return p

def foldseek_db_exists(db: str) -> bool:
    p=Path(db)
    return p.exists() or any(p.parent.glob(p.name+".*"))

def run_cmd(args, timeout=900, cwd=None):
    try:
        p=subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise HTTPException(504, f"Analysis timed out after {timeout} seconds.")
    if p.returncode != 0:
        raise HTTPException(500, (p.stderr or p.stdout or "Analysis program failed")[-4000:])
    return p.stdout, p.stderr

def dssp_annotate_pdb(pdb_bytes: bytes):
    """Return DSSP text and a PDB with HELIX/SHEET records derived from DSSP."""
    exe=shutil.which("mkdssp") or shutil.which("dssp")
    if not exe: return None, pdb_bytes.decode("utf-8", errors="replace")
    with tempfile.TemporaryDirectory() as td:
        src=Path(td)/"input.pdb"; out=Path(td)/"output.dssp"
        src.write_bytes(pdb_bytes)
        stdout,stderr=run_cmd([exe,str(src),str(out)],timeout=180)
        dtext=out.read_text(errors="replace") if out.exists() else stdout
    rows=[]; in_data=False
    for line in dtext.splitlines():
        if line.startswith("  #  RESIDUE"): in_data=True; continue
        if not in_data or len(line)<17 or line[13:14]=="!": continue
        aa=line[13:14]; ss=line[16:17]
        if not aa.strip() or not aa.isalpha(): continue
        try: resnum=int(line[5:10].strip())
        except ValueError: continue
        chain=line[11:12].strip() or " "
        kind="H" if ss in "HGI" else ("E" if ss in "BE" else "C")
        rows.append((chain,resnum,aa,kind))
    segments=[]
    for row in rows:
        chain,resnum,aa,kind=row
        if kind not in ("H","E"): continue
        if segments and segments[-1]["chain"]==chain and segments[-1]["kind"]==kind and resnum<=segments[-1]["end"]+1:
            segments[-1]["end"]=resnum; segments[-1]["endaa"]=aa
        else:
            segments.append({"chain":chain,"start":resnum,"end":resnum,"startaa":aa,"endaa":aa,"kind":kind})
    helix_no=sheet_no=0; records=[]
    for seg in segments:
        length=seg["end"]-seg["start"]+1
        if seg["kind"]=="H":
            helix_no+=1
            # Write HELIX using the standard PDB fixed-column specification.
            rec=list(" "*80); rec[0:6]="HELIX "; rec[7:10]=f"{helix_no:3d}"; rec[11:14]=f"{('H'+str(helix_no))[:3]:>3}"
            rec[15:18]=f"{seg['startaa']:>3}"; rec[19]=seg["chain"]; rec[21:25]=f"{seg['start']:4d}"
            rec[27:30]=f"{seg['endaa']:>3}"; rec[31]=seg["chain"]; rec[33:37]=f"{seg['end']:4d}"
            rec[38:40]=f"{1:2d}"; rec[71:76]=f"{length:5d}"; records.append("".join(rec).rstrip())
        else:
            sheet_no+=1
            # Write SHEET using the standard PDB fixed-column specification.
            rec=list(" "*80); rec[0:6]="SHEET "; rec[7:10]=f"{sheet_no:3d}"; rec[11:14]=f"{('S'+str(sheet_no))[:3]:>3}"
            rec[14:16]=f"{1:2d}"; rec[17:20]=f"{seg['startaa']:>3}"; rec[21]=seg["chain"]
            rec[22:26]=f"{seg['start']:4d}"; rec[28:31]=f"{seg['endaa']:>3}"; rec[32]=seg["chain"]
            rec[33:37]=f"{seg['end']:4d}"; rec[38:40]=f"{0:2d}"; records.append("".join(rec).rstrip())
    pdb=pdb_bytes.decode("utf-8", errors="replace")
    # Replace pre-existing secondary-structure annotations so that the assignment is coordinate-derived.
    lines=[x for x in pdb.splitlines() if not x.startswith(("HELIX ","SHEET "))]
    insert_at=next((i for i,x in enumerate(lines) if x.startswith(("MODEL ","ATOM  ","HETATM"))),len(lines))
    lines[insert_at:insert_at]=records
    return dtext,"\n".join(lines)+"\n"

@app.get("/")
def root(): return {"service":"ASPIRE Lab Bioinformatics API", "version":APP_VERSION, "docs":"/docs"}

@app.get("/api/health")
def health():
    tools={n: bool(shutil.which(n)) for n in ["mafft","mkdssp","dssp","USalign","foldseek"]}
    return {"status":"ok", "version":APP_VERSION, "tools":tools,
            "foldseek_database_configured":bool(os.getenv("FOLDSEEK_DB") and foldseek_db_exists(os.getenv("FOLDSEEK_DB")))}

@app.post("/api/blast")
def blast(req: SequenceRequest):
    if req.sequence.count(">")>1: raise HTTPException(422,"BLASTp accepts one query sequence per request. Submit each FASTA record separately.")
    seq=clean_sequence(req.sequence)
    if req.program not in ("blastp",): raise HTTPException(422,"Only protein BLAST (blastp) is supported.")
    if req.database not in ("nr","refseq_protein","swissprot"): raise HTTPException(422,"Choose nr, refseq_protein or swissprot.")
    if not (0 < req.expect <= 100): raise HTTPException(422,"E-value must be between 0 and 100.")
    if not (1 <= req.hitlist_size <= 100): raise HTTPException(422,"Hit list size must be 1–100.")
    base="https://blast.ncbi.nlm.nih.gov/Blast.cgi"
    headers={"User-Agent":"ASPIRE-Lab-Bioinformatics/1.0 (academic research contact via website)"}
    try:
        sub=requests.post(base,data={"CMD":"Put","PROGRAM":"blastp","DATABASE":req.database,
            "QUERY":">ASPIRE_query\n"+seq,"EXPECT":req.expect,"HITLIST_SIZE":req.hitlist_size,
            "FORMAT_TYPE":"XML"},headers=headers,timeout=60)
        sub.raise_for_status()
        m=re.search(r"RID = ([A-Z0-9-]+)",sub.text)
        if not m: raise RuntimeError("NCBI did not return a BLAST request ID: "+sub.text[:500])
        rid=m.group(1); xml_text=None
        for _ in range(120):
            time.sleep(5)
            chk=requests.get(base,params={"CMD":"Get","RID":rid,"FORMAT_OBJECT":"SearchInfo"},headers=headers,timeout=30)
            chk.raise_for_status()
            if "Status=FAILED" in chk.text: raise RuntimeError("NCBI BLAST job failed.")
            if "Status=未知" in chk.text: raise RuntimeError("NCBI returned an unknown BLAST status.")
            if "Status=READY" in chk.text and "ThereAreHits=yes" in chk.text:
                out=requests.get(base,params={"CMD":"Get","RID":rid,"FORMAT_TYPE":"XML"},headers=headers,timeout=90)
                out.raise_for_status(); xml_text=out.text; break
            if "Status=READY" in chk.text and "ThereAreHits=no" in chk.text:
                out=requests.get(base,params={"CMD":"Get","RID":rid,"FORMAT_TYPE":"XML"},headers=headers,timeout=90)
                out.raise_for_status(); xml_text=out.text; break
        if xml_text is None: raise TimeoutError("NCBI BLAST did not finish within 10 minutes. Retry later.")
        root=ET.fromstring(xml_text); hits=[]
        for hit in root.findall(".//Hit"):
            hsp=hit.find(".//Hsp")
            hits.append({"accession":hit.findtext("Hit_accession",""),"id":hit.findtext("Hit_id",""),
                "description":hit.findtext("Hit_def",""),"identity":hsp.findtext("Hsp_identity") if hsp is not None else None,
                "align_len":hsp.findtext("Hsp_align-len") if hsp is not None else None,
                "evalue":hsp.findtext("Hsp_evalue") if hsp is not None else None,
                "bit_score":hsp.findtext("Hsp_bit-score") if hsp is not None else None})
        tsv="accession\tid\tdescription\tidentity\talignment_length\tevalue\tbit_score\n"+"\n".join(
            "\t".join(str(h[k] or "") for k in ["accession","id","description","identity","align_len","evalue","bit_score"]) for h in hits)
        return {"rid":rid,"database":req.database,"program":"blastp","query_length":len(seq),"expect":req.expect,
                "hitlist_size":req.hitlist_size,"retrieved_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
                "hits":hits,"xml":xml_text,"tsv":tsv,
                "note":"NCBI BLAST result. Archive the RID, database, parameters and retrieval date with the output."}
    except requests.RequestException as e: raise HTTPException(502,"NCBI BLAST connection error: "+str(e))
    except TimeoutError as e: raise HTTPException(504,str(e))
    except Exception as e: raise HTTPException(502,"BLAST failed: "+str(e))

@app.post("/api/msa")
def msa(req: MSARequest):
    records=parse_fasta(req.fasta)
    if len(records)<2: raise HTTPException(422,"Provide at least two FASTA sequences for MSA.")
    with tempfile.TemporaryDirectory() as td:
        inp=Path(td)/"input.fasta"
        inp.write_text("".join(f">{n}\n{s}\n" for n,s in records))
        cmd=[executable("mafft"),"--auto","--thread","1",str(inp)]
        stdout,stderr=run_cmd(cmd,timeout=600)
    aligned_lengths=[len(line.strip()) for line in stdout.splitlines() if line.strip() and not line.startswith(">")]
    return {"alignment":stdout,"format":"FASTA aligned","sequence_count":len(records),"length":max(aligned_lengths,default=0),
            "program":"MAFFT --auto","stderr":stderr[-1000:]}

@app.post("/api/predict")
def predict(req: PredictRequest):
    seq=clean_sequence(req.sequence)
    if len(seq)>400: raise HTTPException(422,"This public ESMFold endpoint is limited to 400 residues by this interface. Use ColabFold for longer sequences.")
    try:
        r=requests.post("https://api.esmatlas.com/foldSequence/v1/pdb/",data=seq,
                        headers={"Content-Type":"text/plain","User-Agent":"ASPIRE-Lab/1.0"},timeout=240)
        if not r.ok: raise HTTPException(502,f"ESMFold service returned HTTP {r.status_code}: {r.text[:500]}")
        pdb=r.text
        if "ATOM" not in pdb or "END" not in pdb: raise HTTPException(502,"Prediction service returned an invalid or incomplete PDB response.")
        dssp_error=None
        try: annotated_dssp, annotated_pdb=dssp_annotate_pdb(pdb.encode())
        except HTTPException as e: annotated_dssp=None; annotated_pdb=pdb; dssp_error=str(e.detail)
        warning="Computational prediction, not an experimental structure. Inspect confidence values (commonly stored in the B-factor column), validate oligomeric state/ligands and compare with experimental evidence. Public service availability and limits may change. HELIX/SHEET records are added only when DSSP completes successfully on the backend."
        if dssp_error: warning += " DSSP annotation was not completed: "+dssp_error
        return {"pdb":annotated_pdb,"format":"PDB","method":"ESMFold public inference endpoint","sequence_length":len(seq),
                "secondary_structure_annotated":annotated_dssp is not None,"warning":warning}
    except requests.RequestException as e: raise HTTPException(502,"ESMFold request failed: "+str(e))

@app.post("/api/dssp")
async def dssp(file: UploadFile=File(...)):
    raw=await file.read()
    if len(raw)>MAX_UPLOAD: raise HTTPException(413,"PDB file exceeds upload limit.")
    if b"ATOM" not in raw: raise HTTPException(422,"Upload a PDB coordinate file containing ATOM records.")
    dssp_text, annotated_pdb=dssp_annotate_pdb(raw)
    if dssp_text is None: raise HTTPException(503,"DSSP is not installed. Install mkdssp on the backend host.")
    counts={"helix":0,"strand":0,"coil_or_turn":0}; rows=[]; in_data=False
    for line in dssp_text.splitlines():
        if line.startswith("  #  RESIDUE"): in_data=True; continue
        if not in_data or len(line)<17 or line[13:14]=="!": continue
        aa=line[13:14]; ss=line[16:17]
        if aa.strip() and aa.isalpha():
            kind="helix" if ss in "HGI" else ("strand" if ss in "BE" else "coil_or_turn")
            counts[kind]+=1; rows.append({"residue":line[5:11].strip(),"aa":aa,"secondary_structure":ss or "-","class":kind})
    return {"assignments":rows,"counts":counts,"total_residues":len(rows),"raw_dssp":dssp_text,"annotated_pdb":annotated_pdb,
            "method":"DSSP (mkdssp)","note":"Secondary structure is assigned from the supplied atomic coordinates. HELIX/SHEET records are inserted into the downloadable PDB so compatible cartoon viewers can distinguish helices, strands and loops. Missing residues and chain breaks can affect assignments."}

@app.post("/api/superimpose")
async def superimpose(mobile: UploadFile=File(...), target: UploadFile=File(...)):
    a=await mobile.read(); b=await target.read()
    if max(len(a),len(b))>MAX_UPLOAD: raise HTTPException(413,"Each PDB file must be below upload limit.")
    if b"ATOM" not in a or b"ATOM" not in b: raise HTTPException(422,"Both inputs must be PDB coordinate files.")
    exe=executable("USalign")
    with tempfile.TemporaryDirectory() as td:
        pa=Path(td)/"mobile.pdb"; pb=Path(td)/"target.pdb"; po=Path(td)/"superposed.pdb"
        pa.write_bytes(a); pb.write_bytes(b)
        stdout,stderr=run_cmd([exe,str(pa),str(pb),"-o",str(po)],timeout=300)
        candidates=[po]+sorted(Path(td).glob("superposed*"))
        chosen=next((x for x in candidates if x.exists() and x.is_file() and x.stat().st_size>0),None)
        pdb=chosen.read_text(errors="replace") if chosen else ""
        if not pdb or "ATOM" not in pdb: raise HTTPException(500,"US-align ran but did not produce a readable superposed PDB. Review the program output: "+stdout[-2000:])
    tm=re.findall(r"TM-score=\s*([0-9.]+)",stdout)
    rms=re.search(r"RMSD=\s*([0-9.]+)",stdout)
    return {"pdb":pdb,"stdout":stdout,"tm_scores":tm,"rmsd":rms.group(1) if rms else None,
            "method":"US-align","note":"Review chain selection, residue correspondence, alignment length and normalization convention in the full US-align output. TM-scores can be normalized by either structure length."}

@app.post("/api/foldseek")
async def foldseek(file: UploadFile=File(...), max_hits: int=Form(100)):
    raw=await file.read()
    if len(raw)>MAX_UPLOAD: raise HTTPException(413,"PDB file exceeds upload limit.")
    if b"ATOM" not in raw: raise HTTPException(422,"Upload a PDB coordinate file.")
    db=os.getenv("FOLDSEEK_DB")
    if not db or not foldseek_db_exists(db): raise HTTPException(503,"Foldseek database is not configured. Set FOLDSEEK_DB to the prefix/path of a prepared Foldseek database on the backend server.")
    if not 1<=max_hits<=500: raise HTTPException(422,"max_hits must be 1–500.")
    exe=executable("foldseek")
    with tempfile.TemporaryDirectory() as td:
        q=Path(td)/"query.pdb"; out=Path(td)/"hits.tsv"; tmp=Path(td)/"tmp"
        q.write_bytes(raw)
        fmt="query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits"
        stdout,stderr=run_cmd([exe,"easy-search",str(q),db,str(out),str(tmp),"--format-output",fmt,"--max-seqs",str(max_hits)],timeout=1800)
        tsv=out.read_text(errors="replace") if out.exists() else ""
    return {"tsv":tsv,"format":fmt,"program":"Foldseek easy-search","database":db,
            "note":"Results depend on the exact database build/release and search parameters. Record the database source, version and date separately."}
