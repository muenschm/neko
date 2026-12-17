#!/usr/bin/env python3
"""Check a Neko .nmsh hex mesh: size, zones, curved elements and conformity.

Neko connects elements through the global vertex ids stored in the .nmsh and
does not check that every boundary face carries a zone. A gap, a duplicated
vertex or a non-conforming interface therefore runs without an error but
leaves the two sides uncoupled. This script reports

- the number of elements, curved elements and zone facets,
- every labeled zone with its facet count and bounding box (to find the zone
  numbers for the case file),
- faces shared by 1, 2 or more elements (by vertex ids),
- boundary faces without a zone, with their bounding box, and how many of them
  coincide with another such face (duplicated vertices with different ids).

For a closed, conforming mesh the last numbers are 0.

Usage: python3 nmsh_check.py mesh.nmsh
Needs numpy. Main memory (RAM): about 1 kB per element plus the file size,
measured 1.0 GB peak for a 306 MB file with 1.33 M elements (5 s, one core).
The script only reads the mesh and writes nothing to disk.
The element count alone: od -A n -t d4 -N 8 mesh.nmsh  (prints nelv and gdim)
"""
import sys
import numpy as np

HEX = np.dtype([('e', '<i4'), ('v', [('id', '<i4'), ('x', '<f8', 3)], 8)])
ZONE = np.dtype([('e', '<i4'), ('f', '<i4'), ('p_e', '<i4'), ('p_f', '<i4'),
                 ('pt', '<i4', 4), ('type', '<i4')])
CURVE_SIZE = 4 + 5 * 12 * 8 + 12 * 4
# Neko hex faces (hex.f90, face_nodes) in Neko's symmetric vertex numbering,
# 0-based; the .nmsh stores the vertices cyclically, and the reader maps them
# with p = (v1, v2, v4, v3, v5, v6, v8, v7) (nmsh_file.f90)
FACES_SYM = np.array([[0, 4, 6, 2], [1, 5, 7, 3], [0, 1, 5, 4],
                      [2, 3, 7, 6], [0, 1, 3, 2], [4, 5, 7, 6]])
FACES = np.array([0, 1, 3, 2, 4, 5, 7, 6])[FACES_SYM]


def bbox(p):
    return ('x %.4g..%.4g  y %.4g..%.4g  z %.4g..%.4g'
            % (p[:, 0].min(), p[:, 0].max(), p[:, 1].min(), p[:, 1].max(),
               p[:, 2].min(), p[:, 2].max()))


def main(path):
    raw = np.memmap(path, dtype='u1', mode='r')
    nelv, gdim = np.frombuffer(raw[:8], '<i4')
    if gdim != 3:
        sys.exit('only 3D (hex) meshes are supported, gdim = %d' % gdim)
    off = 8
    el = np.frombuffer(raw[off:off + nelv * HEX.itemsize], HEX)
    off += nelv * HEX.itemsize
    nzones = int(np.frombuffer(raw[off:off + 4], '<i4')[0]); off += 4
    zn = np.frombuffer(raw[off:off + nzones * ZONE.itemsize], ZONE)
    off += nzones * ZONE.itemsize
    ncurves = int(np.frombuffer(raw[off:off + 4], '<i4')[0]); off += 4
    off += ncurves * CURVE_SIZE
    print('file %s: %d bytes, sections end at %d (%s)'
          % (path, raw.size, off, 'ok' if off == raw.size else 'MISMATCH'))
    print('elements %d, zone facets %d, curved elements %d'
          % (nelv, nzones, ncurves))

    vid = el['v']['id']                              # (nelv, 8), int32 view
    xyz = el['v']['x']                               # (nelv, 8, 3)
    print('vertex ids: %d unique, range %d..%d'
          % (np.unique(vid).size, vid.min(), vid.max()))
    print('domain: ' + bbox(xyz.reshape(-1, 3)))

    # faces by sorted vertex ids
    fv = np.sort(vid[:, FACES], axis=2).reshape(-1, 4)        # (6 nelv, 4)
    order = np.lexsort(fv.T[::-1])
    fs = fv[order]
    new = np.r_[True, np.any(fs[1:] != fs[:-1], axis=1)]
    grp = np.cumsum(new) - 1
    cnt = np.bincount(grp)
    mult = cnt[grp]                                  # multiplicity, sorted order
    face_mult = np.empty_like(mult); face_mult[order] = mult
    print('faces: %d interior (2 elements), %d boundary (1 element), %d shared '
          'by more than 2 elements'
          % ((cnt == 2).sum(), (cnt == 1).sum(), (cnt > 2).sum()))

    # zones: element ids are global ids (1-based) as stored in the elements
    eid2row = {int(e): i for i, e in enumerate(el['e'])}
    zrow = np.array([eid2row.get(int(e), -1) for e in zn['e']])
    if (zrow < 0).any():
        print('WARNING: %d zone facets refer to unknown elements' % (zrow < 0).sum())
    zface = zrow * 6 + (zn['f'] - 1)
    ok = zrow >= 0
    def centre(fidx):
        # centres of the faces with global face index fidx = 6 * row + facet
        return xyz[fidx // 6][np.arange(fidx.size)[:, None], FACES[fidx % 6]].mean(axis=1)
    print('\nlabeled zones (type 7): label, facets, bounding box of facet centres')
    lab = zn['p_f'][ok & (zn['type'] == 7)]
    zf7 = zface[ok & (zn['type'] == 7)]
    for L in np.unique(lab):
        f = zf7[lab == L]
        print('  zone %3d: %8d facets  %s' % (L, f.size, bbox(centre(f))))
    other = np.unique(zn['type'][zn['type'] != 7])
    if other.size:
        print('  other zone types present:', other.tolist())
    nz_not_bnd = (face_mult[zface[ok]] != 1).sum()
    if nz_not_bnd:
        print('WARNING: %d zone facets are not boundary faces' % nz_not_bnd)

    bnd = np.flatnonzero(face_mult == 1)
    zoned = np.zeros(6 * nelv, bool); zoned[zface[ok]] = True
    free = bnd[~zoned[bnd]]
    print('\nboundary faces without a zone: %d' % free.size)
    if free.size:
        c = centre(free)
        print('  where: ' + bbox(c))
        scale = np.abs(xyz).max()
        key = np.round(c / (1e-9 * scale)).astype(np.int64)
        _, inv, kc = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        dup = (kc[inv.ravel()] > 1).sum()
        print('  of these, %d coincide with another unzoned face '
              '(duplicated vertices with different ids)' % dup)
        print('  -> the mesh is not closed or not conforming there; Neko treats '
              'these faces as boundaries without a boundary condition')
    else:
        print('  -> closed and conforming: every boundary face has a zone')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
