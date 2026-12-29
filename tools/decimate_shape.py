"""
Decimate a high-resolution shape model (OBJ) to a facet count a TPM can afford.

The post-DART SPC models in the Hera SPICE archive have 3.1 million facets; the TPM builds a
facet-to-facet visibility graph, so it needs a few thousand. Quadric edge-collapse decimation
keeps the global shape and the large concavities; vertices stay in the source frame and units
(km, DIDYMOS_FIXED / DIMORPHOS_FIXED for the Hera DSKs).

    python3 tools/decimate_shape.py shape/raw/g_01165mm_spc_obj_didy_0000n00000_v003.obj \
        shape/didymos_spc_v003_4000f.obj --faces 4000

Checks after decimation: closed (every edge shared by two facets), outward winding (positive
signed volume), and the volume change against the source model, which is printed.
Requires open3d and numpy.
"""

import argparse
import os

import numpy as np
import open3d as o3d


def signed_volume(V, F):
    """Signed volume of a closed triangle mesh (positive for outward winding)."""
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    return np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0


def is_closed(F):
    """Every undirected edge used by exactly two facets."""
    e = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    _, counts = np.unique(e, axis=0, return_counts=True)
    return bool(np.all(counts == 2))


def write_obj(path, V, F, header):
    tmp = path + ".part"
    with open(tmp, "w") as f:
        for line in header:
            f.write(f"# {line}\n")
        np.savetxt(f, V, fmt="v %.9f %.9f %.9f")
        np.savetxt(f, F + 1, fmt="f %d %d %d")
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", help="high-resolution OBJ")
    ap.add_argument("target", help="decimated OBJ to write")
    ap.add_argument("--faces", type=int, required=True, help="target number of facets")
    args = ap.parse_args()

    mesh = o3d.io.read_triangle_mesh(args.source)
    mesh.remove_duplicated_vertices()
    mesh.remove_degenerate_triangles()
    V0, F0 = np.asarray(mesh.vertices), np.asarray(mesh.triangles)
    vol0 = abs(signed_volume(V0, F0))

    dec = mesh.simplify_quadric_decimation(target_number_of_triangles=args.faces)
    dec.remove_degenerate_triangles()
    dec.remove_unreferenced_vertices()
    V, F = np.asarray(dec.vertices).copy(), np.asarray(dec.triangles).copy()
    if not is_closed(F):
        raise SystemExit("Decimated mesh is not closed; try another --faces value.")
    vol = signed_volume(V, F)
    if vol < 0:  # inward winding: flip every facet
        F = F[:, ::-1]
        vol = -vol

    r_eq = (3 * vol / (4 * np.pi)) ** (1 / 3)
    header = [
        f"Decimated from {os.path.basename(args.source)} ({len(F0)} facets) to {len(F)} facets",
        "by quadric edge collapse (tools/decimate_shape.py, open3d). Units and frame of the source.",
        f"Volume {vol:.9e} (source {vol0:.9e}, change {100 * (vol / vol0 - 1):+.3f} %), "
        f"equivalent radius {r_eq:.6f}",
    ]
    write_obj(args.target, V, F, header)
    print("\n".join(header))


if __name__ == "__main__":
    main()
