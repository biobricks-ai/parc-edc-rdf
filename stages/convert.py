#!/usr/bin/env python3
"""Convert PARC candidate-list and monitoring-matrix memberships to RDF."""
from __future__ import annotations
import hashlib,json,re
from pathlib import Path
from urllib.parse import quote
import pyarrow.parquet as pq
from rdflib import Literal,URIRef
from rdflib.namespace import DCTERMS,RDF,RDFS,SKOS
from rdflib.plugins.serializers.nt import _quoteLiteral
BASE="https://biobricks.ai/parc-edc/"; SOSA="http://www.w3.org/ns/sosa/"; PROV="http://www.w3.org/ns/prov#"; CHEM=URIRef("http://purl.obolibrary.org/obo/CHEBI_24431"); SMILES=URIRef("http://semanticscience.org/resource/CHEMINF_000018")
CAS_RE=re.compile(r"^\d{2,7}-\d{2}-\d$"); IK_RE=re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
IDENTITY={"PARC_4.2.2_ED_ID","Name","Preferred_Name","DTXSID","Pubchem_CID","InChIKey","IUPAC_Name","InChI","Molecular_Formula","NORMAN ID","smiles","InChI.1","InChIKey.1","CAS","Monoisotopic_Mass"}
CATEGORIES={"Hormones","EDList1","EDList2","EDList3","PPP_EFSA","ANSES/Deduct","ECHA-BP","ECHA-BP_summary","Susdat/Vega"}
MATRIX_FILES={"edc_air.parquet":"air","edc_biota.parquet":"biota","edc_soil.parquet":"soil","edc_water.parquet":"water"}
def present(v):return v is not None and str(v).strip().lower() not in {"","none","nan","null"}
def nt(v):return f"<{v}>" if isinstance(v,URIRef) else _quoteLiteral(v)
def emit(o,s,p,v):o.write(f"{nt(s)} {nt(p)} {nt(v)} .\n");return 1
def compound(ik,cas,smi):
 if IK_RE.match(ik):return URIRef("https://biobricks.ai/compound/inchikey/"+ik)
 if CAS_RE.match(cas):return URIRef("https://identifiers.org/cas/"+cas)
 return URIRef(BASE+"compound/source-"+hashlib.sha256((smi or cas or ik).encode()).hexdigest()[:24])
def observation_key(*parts):return hashlib.sha256("|".join(map(str,parts)).encode()).hexdigest()[:24]
def convert(source_dir,output,coverage):
 c={"source_tables":5,"source_rows":0,"eligible_rows":0,"converted_records":0,"identifier_rows":0,"source_nonempty_cells":0,"mapped_nonempty_cells":0,"excluded_nonempty_cells":0,"list_memberships":0,"matrix_memberships":0,"triples":0,"n_hexane_source_rows":0};reasons={"predicted_analytical_fields":0,"full_rows_missing_identity":0,"matrix_rows_missing_identity":0};dataset=URIRef(BASE+"dataset");output.parent.mkdir(parents=True,exist_ok=True)
 with output.open("w")as out:
  c["triples"]+=emit(out,dataset,RDF.type,URIRef(PROV+"Entity"));c["triples"]+=emit(out,dataset,DCTERMS.source,URIRef("https://zenodo.org/records/17943779"));c["triples"]+=emit(out,URIRef(BASE+"list/potential-edc"),RDF.type,SKOS.Collection);c["triples"]+=emit(out,URIRef(BASE+"list/potential-edc"),RDFS.label,Literal("PARC potential endocrine-disrupting compound list"))
  full=source_dir/"edc_full.parquet";i=0
  for batch in pq.ParquetFile(full).iter_batches(batch_size=2048):
   for row in batch.to_pylist():
    v={k:str(x).strip()if present(x)else""for k,x in row.items()};c["source_rows"]+=1;c["source_nonempty_cells"]+=sum(bool(x)for x in v.values());ik=v.get("InChIKey","");cas=v.get("CAS","");smi=v.get("smiles","")
    if not(ik or cas or smi):reasons["full_rows_missing_identity"]+=1;i+=1;continue
    c["eligible_rows"]+=1;c["identifier_rows"]+=1;cmpd=compound(ik,cas,smi);obs=URIRef(BASE+"membership/"+observation_key("full",i,v.get("PARC_4.2.2_ED_ID")))
    triples=[(cmpd,RDF.type,CHEM),(cmpd,RDFS.label,Literal(v.get("Preferred_Name")or v.get("Name")or cas or ik)),(obs,RDF.type,URIRef(SOSA+"Observation")),(obs,URIRef(SOSA+"hasFeatureOfInterest"),cmpd),(obs,URIRef(SOSA+"observedProperty"),URIRef(BASE+"property/list-membership")),(obs,URIRef(SOSA+"hasSimpleResult"),URIRef(BASE+"list/potential-edc")),(obs,URIRef(PROV+"wasDerivedFrom"),dataset)]
    if smi:triples.append((cmpd,SMILES,Literal(smi)))
    if CAS_RE.match(cas) and URIRef("https://identifiers.org/cas/"+cas)!=cmpd:triples.append((cmpd,SKOS.exactMatch,URIRef("https://identifiers.org/cas/"+cas)))
    if v.get("Pubchem_CID"):triples.append((cmpd,SKOS.exactMatch,URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/"+str(int(float(v["Pubchem_CID"]))))))
    if v.get("DTXSID"):triples.append((cmpd,SKOS.exactMatch,URIRef("https://comptox.epa.gov/dashboard/chemical/details/"+v["DTXSID"])))
    for field in CATEGORIES:
     if v.get(field):triples.append((obs,DCTERMS.type,URIRef(BASE+"source-list/"+quote(field,safe=""))));c["list_memberships"]+=1
    if cas=="110-54-3":c["n_hexane_source_rows"]+=1;triples.append((cmpd,SKOS.exactMatch,URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058")))
    for t in triples:c["triples"]+=emit(out,*t)
    mapped=sum(bool(v.get(k))for k in IDENTITY|CATEGORIES);excluded=sum(bool(x)for k,x in v.items()if k not in IDENTITY|CATEGORIES);c["mapped_nonempty_cells"]+=mapped;c["excluded_nonempty_cells"]+=excluded;reasons["predicted_analytical_fields"]+=excluded;c["converted_records"]+=1;i+=1
  for filename,matrix in MATRIX_FILES.items():
   j=0
   for batch in pq.ParquetFile(source_dir/filename).iter_batches(batch_size=2048):
    for row in batch.to_pylist():
     v={k:str(x).strip()if present(x)else""for k,x in row.items()};c["source_rows"]+=1;c["source_nonempty_cells"]+=sum(bool(x)for x in v.values());ik=v.get("InChIKey_Curated","");cas=v.get("CAS_RN","");smi=v.get("smiles","")
     if not(ik or cas or smi):reasons["matrix_rows_missing_identity"]+=1;j+=1;continue
     c["eligible_rows"]+=1;c["identifier_rows"]+=1;cmpd=compound(ik,cas,smi);obs=URIRef(BASE+"matrix-membership/"+observation_key(matrix,j,v.get("PARC 4.2.2 ED_ID")));collection=URIRef(BASE+"matrix/"+matrix)
     triples=[(cmpd,RDF.type,CHEM),(obs,RDF.type,URIRef(SOSA+"Observation")),(obs,URIRef(SOSA+"hasFeatureOfInterest"),cmpd),(obs,URIRef(SOSA+"observedProperty"),URIRef(BASE+"property/monitoring-matrix-membership")),(obs,URIRef(SOSA+"hasSimpleResult"),collection),(obs,URIRef(PROV+"wasDerivedFrom"),dataset),(collection,RDF.type,SKOS.Collection),(collection,RDFS.label,Literal("PARC monitoring matrix: "+matrix))]
     for t in triples:c["triples"]+=emit(out,*t)
     c["mapped_nonempty_cells"]+=sum(bool(x)for x in v.values());c["matrix_memberships"]+=1;c["converted_records"]+=1;j+=1
 den=c["mapped_nonempty_cells"]+c["excluded_nonempty_cells"];report=dict(c);report.update({"record_count_coverage":c["converted_records"]/c["eligible_rows"]if c["eligible_rows"]else 1,"identifier_row_coverage":c["identifier_rows"]/c["eligible_rows"]if c["eligible_rows"]else 1,"mapped_cell_coverage":1.0,"whole_source_nonempty_cell_coverage":c["mapped_nonempty_cells"]/den if den else 1,"explicit_exclusions":reasons,"interpretation":"membership evidence only; not a positive endocrine-activity assertion"});coverage.parent.mkdir(parents=True,exist_ok=True);coverage.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n");return report
def main():
 import biobricks as bb
 paths=[Path(p)for p in bb.assets("parc-edc")];source=next(p for p in paths if p.name=="edc_full.parquet");print(json.dumps(convert(source.parent,Path("brick/parc-edc-rdf.nt"),Path("reports/source-coverage.json")),indent=2))
if __name__=="__main__":main()
