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
  coincide with another such face (duplicated vertices with different ids);
  for a closed, conforming mesh these numbers are 0,
- the Jacobian determinants at the 8 corners of every element (trilinear hex
  from the vertices; the curvature of curved elements is not included):
  orientation, the scaled Jacobian (1 = right angles, <= 0 = inverted) and the
  ratio of the smallest to the largest corner determinant, which is ICEM's
  "Determinant 2x2x2", with the worst elements and where they are.

Usage: python3 nmsh_check.py mesh.nmsh
Needs numpy. Main memory (RAM): below 1 kB per element including the file,
measured 0.84 GB peak for a 306 MB file with 1.33 M elements (8 s, one core).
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
SYM = np.array([0, 1, 3, 2, 4, 5, 7, 6])   # symmetric vertex -> .nmsh vertex
FACES = SYM[FACES_SYM]
CURVE = np.dtype([('e', '<i4'), ('d', '<f8', 60), ('t', '<i4', 12)])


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
    curved_ids = np.frombuffer(raw[off:off + ncurves * CURVE_SIZE], CURVE)['e']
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
    del fv, order, fs, new, grp, mult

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
    del face_mult, zoned

    jacobian_check(el, xyz, curved_ids)


def jacobian_check(el, xyz, curved_ids):
    """Corner Jacobians of the trilinear hexes spanned by the 8 vertices."""
    nelv = xyz.shape[0]
    sjmin = np.full(nelv, np.inf)
    dmin = np.full(nelv, np.inf)
    dmax = np.full(nelv, -np.inf)
    for s in range(8):
        i, j, k = s & 1, (s >> 1) & 1, (s >> 2) & 1
        p = xyz[:, SYM[s], :]
        a = xyz[:, SYM[s ^ 1], :] - p        # edges to the neighbours in r, s, t
        b = xyz[:, SYM[s ^ 2], :] - p
        c = xyz[:, SYM[s ^ 4], :] - p
        sign = (1 - 2 * i) * (1 - 2 * j) * (1 - 2 * k)
        det = sign * np.einsum('ij,ij->i', a, np.cross(b, c))
        nrm = (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
               * np.linalg.norm(c, axis=1))
        sj = np.divide(det, nrm, out=np.zeros(nelv), where=nrm > 0)
        np.minimum(sjmin, sj, out=sjmin)
        np.minimum(dmin, det, out=dmin)
        np.maximum(dmax, det, out=dmax)
    ratio = np.where(dmax > 0, dmin / np.where(dmax > 0, dmax, 1.0), -1.0)
    pos = (dmin > 0).sum(); neg = (dmax < 0).sum()
    print('\ncorner Jacobians (8 vertices per element; curvature of curved '
          'elements not included):')
    print('  orientation: %d right-handed, %d left-handed (all corners negative), '
          '%d inverted or degenerate (corners of both signs or zero)'
          % (pos, neg, nelv - pos - neg))
    print('  scaled Jacobian, min over the corners (1 = right angles): min %.3f, '
          'median %.3f' % (sjmin.min(), np.median(sjmin)))
    print('    elements below  0: %d   0.1: %d   0.2: %d   0.3: %d   0.5: %d'
          % tuple((sjmin < v).sum() for v in (0.0, 0.1, 0.2, 0.3, 0.5)))
    print('  determinant ratio min/max (ICEM "Determinant 2x2x2"): min %.3f, '
          '%.1f %% above 0.9' % (ratio.min(), 100.0 * (ratio > 0.9).mean()))
    print('    elements below  0: %d   0.1: %d   0.2: %d   0.3: %d'
          % tuple((ratio < v).sum() for v in (0.0, 0.1, 0.2, 0.3)))
    curved = np.isin(el['e'], curved_ids)
    ctr = xyz.mean(axis=1)
    worst = np.argsort(sjmin)[:10]
    print('  worst elements: id, scaled Jacobian, determinant ratio, curved, centre')
    for w in worst:
        print('    %9d  %7.3f  %7.3f  %-3s  (%.4g, %.4g, %.4g)'
              % (el['e'][w], sjmin[w], ratio[w], 'yes' if curved[w] else 'no',
                 *ctr[w]))
    low = sjmin < 0.2
    if low.any():
        print('  elements with scaled Jacobian < 0.2: %d (%d curved), centres %s'
              % (low.sum(), (low & curved).sum(), bbox(ctr[low])))
    low = ratio < 0.3
    if low.any():
        print('  elements with determinant ratio < 0.3: %d (%d curved), centres %s'
              % (low.sum(), (low & curved).sum(), bbox(ctr[low])))
    if nelv - pos:
        print('  -> %d elements are not right-handed; Neko needs a positive '
              'Jacobian everywhere' % (nelv - pos))


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
