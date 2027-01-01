"""Word ladders by bidirectional BFS with packed Hamming scores."""

import gc
import os

if __name__ == '__main__':
    gc.disable()  # The search and its tables contain no reference cycles.


# Within each byte, pair rows i and i+250. Each score starts at the
# guard bit used in the comparison of a column's three-bit digits.
BYTE = ((1 << 2000) - 1) // 255
ONES = BYTE * 17
LOW_UNITS = BYTE << 3
HIGH_UNITS = BYTE << 7
UNITS = LOW_UNITS | HIGH_UNITS
PLANES = BYTE * 7, BYTE * 112, BYTE * 24, BYTE * 384
COMPLEMENT = [ONES * (7 - (c & 7)) for c in range(123)]
ASCII_A = ((1 << 4000) - 1) // 255 * 97
ROWS = [None] * 2004
for i in range(500):
    bit = 8 * i + 6 if i < 250 else 8 * (i - 250) + 10
    ROWS[bit + 1] = 1 << bit, i


# One byte is the sum of letter indices (at most 250). The other is
# the XOR of tags. Only adjacent words need distinguishable changes.
MASKS = [[None] * 123 for _ in range(10)]
BLANK = [None] * 26


def change_table():
    # In GF(256), tag(p,x) = g**(25*p+x) for x in 0..25. For a fixed
    # positive difference d, the XOR is tag(p,x) * (1 + g**d). The
    # smaller letter x is at most 24, so all exponents are distinct.
    # Negative differences use the same XOR with the endpoints reversed.
    tags = []
    changes = [[None] * 256 for _ in range(51)]
    power = 1
    for row in MASKS:
        table = bytearray(256)
        for x in range(97, 123):
            table[x] = power
            if x < 122:
                power = (power << 1) ^ (0x11d if power & 128 else 0)
        tags.append(bytes(table))
        for delta in range(1, 26):
            pos = changes[delta]
            neg = changes[-delta]
            for old in range(97, 123 - delta):
                new = old + delta
                key = table[old] ^ table[new]
                pos[key] = row, old, new
                neg[key] = row, new, old
    return tags, changes


TAGS, CHANGES = change_table()


def shortest(start, end, block, size):
    if start == end:
        return 0
    length = len(start)
    stride = length + 1
    extra = length == 10
    if size == 500:
        units = UNITS
    elif size <= 250:
        units = LOW_UNITS >> (8 * (250 - size))
    else:
        units = LOW_UNITS | (HIGH_UNITS >> (8 * (500 - size)))
    full = units << 3
    # 9 - distance, raised by one at length ten to avoid underflow.
    s = t = units * (9 + extra - length)
    masks, blank = MASKS, BLANK
    tables, changes = TAGS, CHANGES
    sums = codes = a = b = 0
    pack = int.from_bytes
    low, high, lower_tags, upper_tags = PLANES
    increment, complement = ONES, COMPLEMENT
    for p, letter in enumerate(end):
        col = block[p::stride]
        column = pack(col, 'little')
        other = start[p]
        table = tables[p]
        sums += column
        codes ^= pack(col.translate(table), 'little')
        a ^= table[other]
        b ^= table[letter]

        # Split ASCII into a low digit and one of four groups (12..15).
        upper = column >> (250 * 8 - 4)
        digits = (column & low) | (upper & high)
        tags = (column & lower_tags) | (upper & upper_tags)
        mid = tags & units
        top = (tags >> 1) & units
        both = mid & top
        row = masks[p]
        row[97:] = blank
        row[0] = digits
        row[12] = units ^ (mid | top)
        row[13] = mid ^ both
        row[14] = top ^ both
        row[15] = both

        # Only a matching low digit gives 7 and carries into the guard.
        hit = ((digits ^ complement[letter]) + increment) & row[letter >> 3]
        row[letter] = hit
        t += hit
        if other != letter:
            hit = ((digits ^ complement[other]) + increment) & row[other >> 3]
            row[other] = hit
        s += hit

    # Keep all copies of each endpoint out of its own frontier.
    first = s & full
    target = t & full
    if extra:
        finish = target & (t << 2)
        last = target & (t << 3)
        target = last | finish
        source = first & (s << 2)
        first &= s << 3
    else:
        finish = target & (t << 3)
        last = target ^ finish
        source = first & (s << 3)
        first ^= source
    if not finish or not first:
        return -1
    if first & finish:
        return 1
    if not last:
        return -1
    if first & last:
        return 2

    # Subtract ASCII offsets for all rows at once before unpacking.
    sums -= (ASCII_A >> (8 * (500 - size))) * length
    words = sums.to_bytes(size, 'little')
    tags = codes.to_bytes(size, 'little')
    here = [(sum(start) - 97 * length, a, first, s)]
    there = [(sum(end) - 97 * length, b, last, t)]
    left = full ^ first ^ source
    right = full ^ target
    rows = ROWS
    distance = 2
    following = []
    while True:
        # Each group shares a parent score. Prefer fewer such groups.
        if len(here) > len(there):
            here, there = there, here
            left, right = right, left
            target = full ^ right
        single = len(here) == 1
        for parent, prev, group, base in here:
            while True:
                bit, index = rows[group.bit_length()]
                word = words[index]
                code = tags[index]
                row, old, letter = changes[word - parent][code ^ prev]
                hit = row[letter]
                if hit is None:
                    hit = ((row[0] ^ complement[letter]) + increment) & row[letter >> 3]
                    row[letter] = hit

                # Unvisited words differ from the parent at least twice.
                # Only a new match can bring one within a single step.
                score = base + hit
                found = score & left
                if extra:
                    found &= score << 3
                if found:
                    left ^= found
                    score -= row[old]
                    if bit == group:
                        if single:
                            # A single-word layer can advance in place.
                            if found & target:
                                return distance + 1
                            distance += 1
                            parent, prev, group, base = word, code, found, score
                            continue
                        following.append((word, code, found, score))
                        break
                    following.append((word, code, found, score))
                elif bit == group:
                    break
                single = False
                group ^= bit
        if not following:
            return -1
        distance += 1
        # The first intersection attains the sum of the two BFS radii.
        if left | right != full:
            return distance
        here.clear()
        here, following = following, here


def solve(data):
    pos = data.find(b'\n') + 1
    answers = []
    while pos < len(data):
        stop = data.find(b'\n', pos)
        start, end, count = data[pos:stop].split()
        size = int(count)
        pos = stop + 1 + size * (len(start) + 1)
        answers.append(str(shortest(start, end, data[stop + 1:pos], size)))
    return ('\n'.join(answers) + '\n').encode()


def main():
    src = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    dst = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name, = (f for f in os.listdir(src) if f.endswith('.in'))
    with open(os.path.join(src, name), 'rb') as stream:
        result = solve(stream.read())
    with open(os.path.join(dst, name[:-3] + '.out'), 'wb') as stream:
        stream.write(result)


if __name__ == '__main__':
    main()
