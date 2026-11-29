"""Python mirror of src/sfc.c, used only for drawing the curves."""


def morton_key(x, y, z, bits):
    key = 0
    for b in range(bits - 1, -1, -1):
        key = (key << 3) | (((x >> b) & 1) << 2) | (((y >> b) & 1) << 1) | ((z >> b) & 1)
    return key


def hilbert_key(x, y, z, bits):
    X = [x, y, z]
    M = 1 << (bits - 1)
    Q = M
    while Q > 1:
        P = Q - 1
        for i in range(3):
            if X[i] & Q:
                X[0] ^= P
            else:
                t = (X[0] ^ X[i]) & P
                X[0] ^= t
                X[i] ^= t
        Q >>= 1
    for i in range(1, 3):
        X[i] ^= X[i - 1]
    t = 0
    Q = M
    while Q > 1:
        if X[2] & Q:
            t ^= Q - 1
        Q >>= 1
    for i in range(3):
        X[i] ^= t
    key = 0
    for b in range(bits - 1, -1, -1):
        for i in range(3):
            key = (key << 1) | ((X[i] >> b) & 1)
    return key


def cell_order(name, L):
    bits = max(1, (L - 1).bit_length())
    cells = [(x, y, z) for x in range(L) for y in range(L) for z in range(L)]
    if name == "morton":
        cells.sort(key=lambda c: morton_key(*c, bits))
    elif name == "hilbert":
        cells.sort(key=lambda c: hilbert_key(*c, bits))
    return cells
