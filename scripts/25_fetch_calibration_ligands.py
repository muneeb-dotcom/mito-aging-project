import requests

ligands = {
    "FK866_CID6914657": 6914657,
    "P7C3_CID2836187": 2836187,
    "P7C3A20_CID46853447": 46853447,
}

for name, cid in ligands.items():
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"
    r = requests.get(url)
    r.raise_for_status()
    with open(f"data/raw/{name}.sdf", "wb") as f:
        f.write(r.content)
    print(f"Saved {name}.sdf, {len(r.content)} bytes")