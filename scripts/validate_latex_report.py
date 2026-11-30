"""Check bilingual numerical tables, figure provenance and compiled PDFs.

Use --render to render every page plus contact sheets for visual inspection.
The JSON records mechanical checks; visual review is performed separately.
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import collections
import pymupdf as fitz
from PIL import Image, ImageDraw

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'report_latex'

def tables(s):
    groups=re.findall(r'(?:^\|[^\n]+\n)+',s,re.M)
    result=[]
    for group in groups:
        rows=group.strip().splitlines()[2:]
        result.append([re.findall(r'(?<![A-Za-z])[-−]?\d+(?:\.\d+)?',
                       row.replace('—','~').replace('–','~')) for row in rows])
    return result

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--render',action='store_true');args=parser.parse_args()
    source={k:(OUT/f'source_{k}.md').read_text(encoding='utf-8') for k in ['zh','en']}
    tt={k:tables(v) for k,v in source.items()}
    assert len(tt['zh'])==len(tt['en'])==7
    assert tt['zh']==tt['en'], 'Bilingual numerical table mismatch'
    spectra=json.loads((ROOT/'results/task5_summary.json').read_text())
    assert spectra['_analysis']['future_members']==['r1','r2','r5']
    assert sorted(k for k in spectra if k.startswith('ssp'))==[
        f'{s} {m}' for s in ['ssp245','ssp585'] for m in ['r1','r2','r5']]
    for lang,md in source.items():
        assert not re.search(r'^### 2\.3\b',md,re.M)
        for key,row in spectra.items():
            if key.startswith('_'):continue
            label=('ERSSTv4' if key=='obs (ERSSTv4)' else
                   ('历史 ' if lang=='zh' else 'Historical ')+key if key.startswith('r') else key.upper().replace(' R',' r'))
            match=re.search(r'^\|'+re.escape(label)+r'\|([^\n]+)$',md,re.M)
            assert match,(lang,label)
            cells=match[1].strip('|').split('|')
            assert cells[0]==f"{row['dominant_period_years']:.2f}",(lang,label)
            assert cells[-1]==f"{100*row['cycle_energy_frac_of_variance']:.2f}",(lang,label)
            band=[float(x) for x in re.split('[—–]',cells[2])]
            assert band==row['band_period_years'],(lang,label)
        for row in spectra['_matched_member_means'].values():
            assert f"{100*row['cycle_energy_frac_of_variance']:.2f}%" in md
    manifest=json.loads((OUT/'figure_manifest.json').read_text(encoding='utf-8'))
    assert sorted(map(int,manifest))==list(range(1,25))
    for n,meta in manifest.items():
        image=OUT/'figures'/f'figure{int(n):02d}{meta["extension"]}'
        assert hashlib.sha256(image.read_bytes()).hexdigest()==meta['sha256']
        assert hashlib.sha256((ROOT/meta['source']).read_bytes()).hexdigest()==meta['sha256']
    report={'numerical_tables_identical':True,'spectral_table_matches_recalculation':True,
            'future_spectral_members':['r1','r2','r5'],'tables':7,'figures':24,'references':25,
            'figure_assets_match_sources':True,'pdfs':{}}
    for lang in ['zh','en']:
        content=(OUT/f'content_{lang}.tex').read_text(encoding='utf-8')
        appendix=(OUT/f'appendix_{lang}.tex').read_text(encoding='utf-8')
        assert re.findall(r'\\label\{fig:(\d+)\}',content+appendix)==[str(i) for i in range(1,25)]
        assert '\\includegraphics' not in appendix
        cites={key for group in re.findall(r'\\cite[a-z]*\{([^}]+)\}',content) for key in group.split(',')}
        assert len(cites)==21,(lang,len(cites),cites)
        assert not re.search(r'\bTask\s*[1-8]\b|\bM[1-7]\b',content+appendix,re.I)
        assert '\ufffd' not in content+appendix
        pdf=fitz.open(OUT/f'report_{lang}.pdf')
        links=[];issues=[];texts=[];sizes=[];empty=[];landscape=[]
        for i,page in enumerate(pdf):
            text=page.get_text();texts.append(text)
            links.extend({'page':i+1,'kind':x['kind'],'target':x.get('page',x.get('uri'))} for x in page.get_links())
            assert abs(sorted([page.rect.width,page.rect.height])[0]-595.276)<1
            assert abs(sorted([page.rect.width,page.rect.height])[1]-841.890)<1
            if page.rect.width>page.rect.height:landscape.append(i+1)
            if len(text.strip())<3 and not page.get_images():empty.append(i+1)
            for block in page.get_text('dict',flags=fitz.TEXTFLAGS_DICT & ~fitz.TEXT_PRESERVE_IMAGES)['blocks']:
                for line in block.get('lines',[]):
                    for span in line['spans']:
                        sizes.append(span['size'])
                        rect=fitz.Rect(span['bbox'])*page.rotation_matrix
                        if not (page.rect+(-2,-2,2,2)).contains(rect):
                            issues.append({'page':i+1,'text':span['text'],'bbox':list(rect)})
        whole='\n'.join(texts)
        assert '231170006' in texts[0] and '231170059' in texts[0]
        assert texts[0].index('231170006')<texts[0].index('231170059')
        assert not empty,empty
        assert not issues,issues[:5]
        assert not landscape,landscape
        assert len(links)==1 and all(x['kind'] in (fitz.LINK_GOTO,fitz.LINK_NAMED)
                                    and isinstance(x['target'],int) and x['target']>=0 for x in links),links
        for value in ['0.275','0.552','0.397','0.530','0.558','0.539','0.565','27.3']:
            assert value in whole,(lang,value)
        logfile=(OUT/f'report_{lang}.log').read_text(encoding='utf-8',errors='replace')
        errors=[line for line in logfile.splitlines() if re.search(r'Missing character:|^!|undefined references|Citation .* undefined|Overfull \\[hv]box',line)]
        assert not errors,(lang,errors[:10])
        report['pdfs'][lang]={'pages':len(pdf),'landscape_pages':landscape,'appendix_links':links,
                             'file_bytes':(OUT/f'report_{lang}.pdf').stat().st_size,
                             'sha256':hashlib.sha256((OUT/f'report_{lang}.pdf').read_bytes()).hexdigest(),
                             'blank_pages':empty,'out_of_page_text':issues,'latex_errors_or_overflow':errors}
        if args.render:
            folder=OUT/'qa'/lang;folder.mkdir(parents=True,exist_ok=True)
            thumbs=[]
            for i,page in enumerate(pdf):
                pix=page.get_pixmap(dpi=110,alpha=False)
                pix.save(folder/f'page_{i+1:03d}.png')
                im=Image.frombytes('RGB',[pix.width,pix.height],pix.samples)
                im.thumbnail((400,565))
                cell=Image.new('RGB',(420,600),'#dce1e5');cell.paste(im,((420-im.width)//2,24))
                ImageDraw.Draw(cell).text((12,7),f'{lang.upper()} | PDF page {i+1}',fill='black')
                thumbs.append(cell)
            for start in range(0,len(thumbs),9):
                sheet=Image.new('RGB',(1260,1800),'white')
                for j,im in enumerate(thumbs[start:start+9]):sheet.paste(im,((j%3)*420,(j//3)*600))
                sheet.save(folder/f'contact_{start//9+1:02d}.png')
        pdf.close()
    (OUT/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
