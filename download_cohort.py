"""Fetch public HTAN r7 metadata and bounded, explicitly partial Orion cell tables."""
from pathlib import Path
import hashlib
import json
from urllib.request import Request, urlopen
import pandas as pd

DATA = Path(__file__).resolve().parent / 'cohort-data'
BASE = 'https://huggingface.co/datasets/seandavis/htan/resolve/r7/'
TABLES = ['biospecimen', 'id_provenance', 'imaging_level2_metadata', 'imaging_level4_metadata']
PREVIEW_BYTES = 1048576


def fetch(url, limit=8_000_000, headers=None):
    with urlopen(Request(url, headers=headers or {}), timeout=120) as response:
        content = response.read(limit+1)
    if len(content) > limit:
        raise ValueError(f'Response exceeds {limit} bytes: {url}')
    return content


def main():
    DATA.mkdir(exist_ok=True)
    manifest_path = DATA / 'manifest.json'
    if not manifest_path.exists():
        manifest_path.write_bytes(fetch(BASE+'manifest.json'))
    manifest = json.loads(manifest_path.read_text())
    if manifest['release'] != 'r7':
        raise ValueError('Expected HTAN r7')
    for name in TABLES:
        entry = next(t for t in manifest['tables'] if t['name'] == name)
        path = DATA / entry['file']
        content = path.read_bytes() if path.exists() else fetch(BASE+entry['file'])
        if hashlib.sha256(content).hexdigest() != entry['sha256']:
            raise ValueError(f'Checksum mismatch: {name}')
        path.write_bytes(content)
    lineage = pd.read_parquet(DATA/'id_provenance.parquet')
    previews = []
    for label, filename in [('CRC01','P37_S29-CRC01.csv'), ('CRC02','P37_S30-CRC02.csv')]:
        match = lineage[lineage.Filename.str.endswith('/'+filename, na=False)].drop_duplicates('HTAN_Data_File_ID')
        if len(match) != 1:
            raise ValueError(f'Ambiguous or absent HTAN mapping: {filename}')
        source = match.iloc[0]
        url = f'https://lin-2023-orion-crc.s3.amazonaws.com/data/{label}/{filename}'
        path = DATA / (label+'-preview.csv')
        if not path.exists():
            content = fetch(url, PREVIEW_BYTES, {'Range':f'bytes=0-{PREVIEW_BYTES-1}'})
            content = content[:content.rfind(b'\n')+1]
            path.write_bytes(content)
        previews.append({
            'label':label, 'preview_file':path.name, 'url':url,
            'participant_id':str(source.HTAN_Participant_ID),
            'specimen_id':str(source.HTAN_Assayed_Biospecimen_ID),
            'file_id':str(source.HTAN_Data_File_ID), 'synapse_id':str(source.entityId),
            'source_filename':str(source.Filename), 'bytes':path.stat().st_size,
            'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'sampling':'First complete CSV rows within first 1 MiB; spatially biased; not a whole tissue.',
        })
    (DATA/'previews.json').write_text(json.dumps(previews,indent=2)+'\n')
    print('Verified HTAN r7 tables and previews:', ', '.join(p['label'] for p in previews))


if __name__ == '__main__':
    main()
