import numpy as np

def extract_fault_id_and_assemble(
        n_i: int,
        n_j: int,
        n_k: int,
        fault_id,
        coor_npy,
        save_path
    ):

    # one value per cell, otherwise every fault id is shifted (a header number read as a value
    # shifted the 2026-07-11 file by 2 cells in i)
    if len(fault_id) != n_i * n_j * n_k:
        raise ValueError(f"{len(fault_id)} fault id values, expected n_i x n_j x n_k = {n_i * n_j * n_k}")

    # initialize a nan array for fault id
    nan_slice = np.full((n_i,n_j,n_k,1), np.nan)
    coor_fault_npy = np.concatenate((coor_npy, nan_slice), axis=3)

    # fill the fault id
    for ii in range(n_i):
        for jj in range(n_j):
            for kk in range(n_k):
                coor_fault_npy[ii,jj,kk,3] = fault_id[kk*n_j*n_i+jj*n_i+ii]

    # coor_fault_npy[:,:,:,3] = coor_fault_npy[:,:,:,3].astype(int)
    coor_fault_npy[:,:,:,3].dtype

    # flip the j direction, because Petrel count j from top to bottom, and CMG count j from bottom to top.
    coor_fault_npy = coor_fault_npy[:,::-1,:,:]

    # fill the non-fault id with nan
    coor_fault_npy[coor_fault_npy == -999] = np.nan

    # save the coor_fault_npy
    np.save(save_path, coor_fault_npy)

    print('Processed file shape (i,j,k, 4):', coor_fault_npy.shape)


PETREL_FAULT_PROPERTY_COLUMNS = ('Fault Name', 'X', 'Y', 'Z', 'I1', 'J1', 'K1', 'I2', 'J2', 'K2',
                                 'Dip', 'Dip direction')


def read_petrel_fault_properties(path):
    """
    Fault-face records of a Petrel 'Fault Property Exporter' text file (dip angle and dip
    azimuth exported, cell origin (I=0, J=max, K)): fault name, X, Y, Z (Z negative down), the
    cells on both sides of the face (I1, J1, K1, I2, J2, K2; Petrel indices, 1-based, -9999
    where a side has no cell) and dip, dip_azimuth in radians (SI values). The column order is
    checked against the header.
    """
    import pandas as pd
    lines = open(path).read().splitlines()
    g = next(i for i, l in enumerate(lines) if l.startswith('Grid'))
    n = int(lines[g + 1].strip())
    names = tuple(lines[g + 2 + c].split('\t')[0].strip() for c in range(n))
    if names != PETREL_FAULT_PROPERTY_COLUMNS:
        raise ValueError(f"unexpected columns {names}; export the fault name, X, Y, Z, both cells, dip angle and dip azimuth")
    df = pd.read_csv(path, sep='\t', skiprows=g + 2 + n, header=None,
                     names=['fault', 'X', 'Y', 'Z', 'I1', 'J1', 'K1', 'I2', 'J2', 'K2', 'dip', 'dip_azimuth'])
    df['fault'] = df['fault'].str.strip()
    return df


def add_fault_dip(coor_faultid, faces, fault_ids, undefined=-9999):
    """
    Append columns 4 and 5, dip angle and dip azimuth (degrees; NaN where column 3 has no fault
    id), to the coordinate/fault-id array (n_i, n_j, n_k, 4) in CMG order (from
    `extract_fault_id_and_assemble`).

    faces     : records of `read_petrel_fault_properties`
    fault_ids : Petrel fault name -> fault id of column 3, e.g. {'fault0': 0, 'fault3': 1}

    Each face record belongs to the cells on both of its sides (Petrel i, j, k -> CMG i - 1,
    n_j - j, k - 1). A fault cell gets the mean dip and the circular-mean dip azimuth of its
    records. A fault cell without records gets the values of the nearest face point of the same
    fault (distance from the cell centre to the point, depth = -Z). Raises if a record's cell
    is not a cell of that fault. Returns the (n_i, n_j, n_k, 6) array and a dict of counts.
    """
    import pandas as pd
    from scipy.spatial import cKDTree
    coor = np.asarray(coor_faultid, float)
    if coor.ndim != 4 or coor.shape[-1] != 4:
        raise ValueError(f"expected (n_i, n_j, n_k, 4) with x, y, z, fault id; got {coor.shape}")
    n_i, n_j, n_k = coor.shape[:3]
    fid = coor[..., 3]
    unknown = sorted(set(faces['fault']) - set(fault_ids))
    if unknown:
        raise ValueError(f"fault names without a fault id: {unknown}")
    faces = faces.assign(fid=faces['fault'].map(fault_ids))
    recs = []
    for s in (1, 2):
        t = faces[faces[f'I{s}'] != undefined]
        recs.append(pd.DataFrame({'i': t[f'I{s}'] - 1, 'j': n_j - t[f'J{s}'], 'k': t[f'K{s}'] - 1,
                                  'fid': t['fid'], 'dip': t['dip'], 'azi': t['dip_azimuth']}))
    r = pd.concat(recs, ignore_index=True)
    inside = r['i'].between(0, n_i - 1) & r['j'].between(0, n_j - 1) & r['k'].between(0, n_k - 1)
    if not inside.all():
        raise ValueError(f"{(~inside).sum()} face records outside the grid")
    cell_fid = fid[r['i'], r['j'], r['k']]
    wrong = ~(cell_fid == r['fid'].to_numpy())
    if wrong.any():
        raise ValueError(f"{wrong.sum()} face records on cells that are not cells of their fault "
                         f"(check the cell origin and the fault_ids mapping)")
    g = r.assign(s=np.sin(r['azi']), c=np.cos(r['azi'])).groupby(['i', 'j', 'k'])
    m = g[['dip', 's', 'c']].mean()
    ii, jj, kk = (m.index.get_level_values(x).to_numpy() for x in ('i', 'j', 'k'))
    dip = np.full((n_i, n_j, n_k), np.nan)
    azi = np.full((n_i, n_j, n_k), np.nan)
    dip[ii, jj, kk] = np.degrees(m['dip'].to_numpy())
    azi[ii, jj, kk] = np.degrees(np.arctan2(m['s'], m['c']).to_numpy() % (2 * np.pi))
    counts = {'from_records': int(len(m))}
    for f in np.unique(fid[~np.isnan(fid)]):
        todo = (fid == f) & np.isnan(dip)
        if todo.any():
            p = faces[faces['fid'] == f]
            _, nn = cKDTree(np.c_[p['X'], p['Y'], -p['Z']]).query(coor[..., :3][todo])
            dip[todo] = np.degrees(p['dip'].to_numpy()[nn])
            azi[todo] = np.degrees(p['dip_azimuth'].to_numpy()[nn])
        counts[f'filled_fault{int(f)}'] = int(todo.sum())
    return np.concatenate([coor, dip[..., None], azi[..., None]], axis=-1), counts


def read_block_size(sr3_path, n_i, n_j, n_k):
    """
    Cell sizes dx, dy, dz (m) from GRID/BLOCKSIZE of a CMG sr3 (all cells, three values per
    cell, i fastest), as (n_i, n_j, n_k, 3) in CMG order. The grid is the same in every run of
    the model, so any sr3 of it can be used.
    """
    import h5py
    with h5py.File(sr3_path, 'r') as f:
        bs = f['SpatialProperties/000000/GRID/BLOCKSIZE'][()]
    if bs.size != 3 * n_i * n_j * n_k:
        raise ValueError(f"BLOCKSIZE has {bs.size} values, expected 3 x {n_i} x {n_j} x {n_k}")
    return bs.reshape(n_k, n_j, n_i, 3).transpose(2, 1, 0, 3)


def add_fault_area(coor_fault_dip, block_size, save_path=None):
    """
    Append column 6, the fault-plane area per fault cell (m2, NaN where column 3 has no fault
    id), to the coordinate/fault/dip array (n_i, n_j, n_k, 6): x, y, z, fault id, dip, dip
    azimuth. block_size (n_i, n_j, n_k, 3) from `read_block_size`. The area is
    post_delta_cfs.fault_cell_area with the cell's own dip and dip azimuth.
    Returns the (n_i, n_j, n_k, 7) array; saved to save_path if given.
    """
    from post_delta_cfs import fault_cell_area, fault_normals
    coor = np.asarray(coor_fault_dip, float)
    if coor.ndim != 4 or coor.shape[-1] != 6:
        raise ValueError(f"expected (n_i, n_j, n_k, 6) with x, y, z, fault id, dip, dip azimuth; got {coor.shape}")
    if block_size.shape != coor.shape[:3] + (3,):
        raise ValueError(f"block_size {block_size.shape} does not match the grid {coor.shape[:3]}")
    fault = ~np.isnan(coor[..., 3])
    if np.isnan(coor[..., 4][fault]).any() or np.isnan(coor[..., 5][fault]).any():
        raise ValueError("fault cells without dip or dip azimuth")
    area = np.full(coor.shape[:3], np.nan)
    n = fault_normals(coor[..., 4][fault], coor[..., 5][fault])
    area[fault] = fault_cell_area(block_size[fault], n)
    out = np.concatenate([coor, area[..., None]], axis=-1)
    if save_path is not None:
        np.save(save_path, out)
    return out
