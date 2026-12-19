"""Writes generator.json and templates/cube.glb of the test-only demo generator (all four primitives). Run once."""
import json, os, struct

here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, "templates"), exist_ok=True)

faces = [((1, 0, 0), (0, 1, 0), (0, 0, 1)), ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),
         ((0, 1, 0), (0, 0, 1), (1, 0, 0)), ((0, -1, 0), (1, 0, 0), (0, 0, 1)),
         ((0, 0, 1), (1, 0, 0), (0, 1, 0)), ((0, 0, -1), (0, 1, 0), (1, 0, 0))]
pos, idx = [], []
for n, u, v in faces:
    b = len(pos)
    for su, sv in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        pos.append(tuple(0.5 * n[k] + 0.5 * su * u[k] + 0.5 * sv * v[k] for k in range(3)))
    idx += [b, b + 1, b + 2, b, b + 2, b + 3]
pbin = b"".join(struct.pack("<3f", *p) for p in pos)
ibin = struct.pack("<%dH" % len(idx), *idx)
while len(ibin) % 4: ibin += b"\0"
binc = pbin + ibin
js = {"asset": {"version": "2.0"}, "scene": 0, "scenes": [{"nodes": [0]}], "nodes": [{"mesh": 0}],
      "meshes": [{"primitives": [{"attributes": {"POSITION": 0}, "indices": 1}]}],
      "accessors": [{"bufferView": 0, "componentType": 5126, "count": len(pos), "type": "VEC3",
                     "min": [-0.5] * 3, "max": [0.5] * 3},
                    {"bufferView": 1, "componentType": 5123, "count": len(idx), "type": "SCALAR"}],
      "bufferViews": [{"buffer": 0, "byteOffset": 0, "byteLength": len(pbin)},
                      {"buffer": 0, "byteOffset": len(pbin), "byteLength": len(idx) * 2}],
      "buffers": [{"byteLength": len(binc)}]}
j = json.dumps(js, separators=(",", ":")).encode()
while len(j) % 4: j += b" "
glb = struct.pack("<4sII", b"glTF", 2, 12 + 8 + len(j) + 8 + len(binc)) + struct.pack("<I4s", len(j), b"JSON") + j + struct.pack("<I4s", len(binc), b"BIN\0") + binc
open(os.path.join(here, "templates", "cube.glb"), "wb").write(glb)

spec = {
    "contract": "0.3", "id": "demo.primitives", "version": 1, "level": 3, "mode": "tile",
    "label": "Demo primitives (test only)",
    "tile_edge_m": 0.001,
    "applies_to": {"ontology": ["UBERON:0002084"], "structure_ids": ["ventricle_l"]},
    "band": {"w_show_m": 1e-05, "w_hide_m": 0.012},
    "needs": {"fields": ["wall_depth"], "tissue": False},
    "budget": {"max_instances": 2500, "max_bytes": 400000, "max_generate_ms": 4},
    "templates": {"cube": {"file": "templates/cube.glb", "tier": "illustrative"}},
    "note": "test-only generator of the viewer runtime: random cubes, spheres, tubes and sheets inside the left ventricle; not a body model",
}
json.dump(spec, open(os.path.join(here, "generator.json"), "w", newline="\n"), indent=1)
print("wrote", len(glb), "byte cube.glb and generator.json")
