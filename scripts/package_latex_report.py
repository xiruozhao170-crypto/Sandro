"""Create a self-contained source ZIP and copy the two final PDFs for delivery."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import shutil
import json
import hashlib

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'report_latex'
DEST=Path.home()/'outputs'/'Sandro_final_report_20261130'

def main():
    # Validation must refer to the PDFs being packaged, not an earlier build.
    validation=json.loads((SOURCE/'validation.json').read_text(encoding='utf-8'))
    DEST.mkdir(parents=True,exist_ok=True)
    for lang in ['zh','en']:
        pdf=SOURCE/f'report_{lang}.pdf'
        assert hashlib.sha256(pdf.read_bytes()).hexdigest()==validation['pdfs'][lang]['sha256']
        shutil.copy2(pdf,DEST/pdf.name)
    sources=sorted([p for p in SOURCE.iterdir() if p.suffix in {'.tex','.md','.json'}]+list((SOURCE/'figures').iterdir()))
    archive=DEST/'Sandro_LaTeX_sources.zip'
    with ZipFile(archive,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for path in sources:z.write(path,path.relative_to(SOURCE).as_posix())
    with ZipFile(archive) as z:
        assert z.testzip() is None
        assert {'report_zh.tex','report_en.tex','preamble.tex','references.tex'}<=set(z.namelist())
        assert len([n for n in z.namelist() if n.startswith('figures/')])==24
    summary={'delivery_folder':str(DEST),'source_zip':archive.name,'source_file_count':len(sources),
             'pages':{lang:validation['pdfs'][lang]['pages'] for lang in ['zh','en']},
             'files':{p.name:{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                      for p in DEST.iterdir() if p.suffix in {'.pdf','.zip'}}}
    (DEST/'delivery_manifest.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
