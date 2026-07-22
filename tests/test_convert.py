import importlib.util
from pathlib import Path
import pyarrow as pa,pyarrow.parquet as pq
from rdflib import Graph,URIRef
R=Path(__file__).parents[1];S=importlib.util.spec_from_file_location("c",R/"stages/convert.py");M=importlib.util.module_from_spec(S);S.loader.exec_module(M)
def test_membership_not_activity_and_n_hexane(tmp_path):
 d=tmp_path/"s";d.mkdir();full={"PARC_4.2.2_ED_ID":"PARC_ED249","Name":"N-hexane","Preferred_Name":"n-Hexane","DTXSID":"DTXSID0021917","Pubchem_CID":8058,"InChIKey":"VLKZOEOYAKHREP-UHFFFAOYSA-N","IUPAC_Name":"Hexane","InChI":"InChI=1S/C6H14","Molecular_Formula":"C6H14","NORMAN ID":"NS00003550","smiles":"CCCCCC","InChI.1":"InChI=1S/C6H14","InChIKey.1":"VLKZOEOYAKHREP-UHFFFAOYSA-N","CAS":"110-54-3","Monoisotopic_Mass":86.1,"ANSES/Deduct":"Anses/Deduct","Pred_RTI_Positive_ESI":"569.16"};pq.write_table(pa.Table.from_pylist([full]),d/"edc_full.parquet")
 matrix={"PARC 4.2.2 ED_ID":"PARC_ED249","NORMAN ID_Curated":"NS00003550","InChIKey_Curated":"VLKZOEOYAKHREP-UHFFFAOYSA-N","InChI_Curated":"InChI=1S/C6H14","smiles":"CCCCCC","NORMAN ID":"NS00003550","CAS_RN":"110-54-3","Name":"n-Hexane"}
 for f in M.MATRIX_FILES:pq.write_table(pa.Table.from_pylist([matrix]),d/f)
 o,c=tmp_path/"o.nt",tmp_path/"c.json";x=M.convert(d,o,c);assert x["record_count_coverage"]==1;assert x["n_hexane_source_rows"]==1;assert x["matrix_memberships"]==4;g=Graph().parse(o,format="nt");cmpd=URIRef("https://biobricks.ai/compound/inchikey/VLKZOEOYAKHREP-UHFFFAOYSA-N");assert(cmpd,M.SKOS.exactMatch,URIRef("https://pubchem.ncbi.nlm.nih.gov/compound/8058"))in g
def test_real_source_complete():
 d=Path("/mnt/raid2/biobricks/parc-edc/brick")
 if not d.exists():return
 x=M.convert(d,Path("/tmp/parc.nt"),Path("/tmp/parc.json"));assert x["source_rows"]==15520;assert x["eligible_rows"]==x["converted_records"]==15437;assert x["explicit_exclusions"]["full_rows_missing_identity"]+x["explicit_exclusions"]["matrix_rows_missing_identity"]==83;assert x["n_hexane_source_rows"]==1
