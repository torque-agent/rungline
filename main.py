"""Bidirectional word-ladder BFS with one packed score per dictionary row."""

import gc
import os


# An equality bit in a column doubles as the low bit of a score.
UNITS = [((1 << (w * 500)) - 1) // ((1 << w) - 1) for w in (4, 5)]
INCREMENTS = [UNITS[0], UNITS[1] << 1]
COMPLEMENTS = [[None] * 97 + [step * (7 - (c & 7)) for c in range(97, 123)]
               for step in INCREMENTS]
FLAGS = [[1 << (w * i + 2 * (w - 1)) for i in range(500)] for w in (4, 5)]
ROWS = {}
EMPTY = [None] * 123

# Interleave even and odd rows in the two nibbles of each byte.
EVEN = int.from_bytes(b'\x08' * 250)
ODD = EVEN << 4
LOW_EVEN = int.from_bytes(b'\x07' * 250)
LOW_ODD = LOW_EVEN << 4
WIDE_LOW = UNITS[1] * 7
ENCODE = bytes.maketrans(b'abcdefghijklmnopqrstuvwxyz', b'123456789abcdefghijklmnopq')


def row_table(length, flags, width):
    # Index by bit_length() of a frontier to avoid division in the search.
    stride = length + 1
    spans = map(slice, range(0, 500 * stride, stride), range(length, 500 * stride, stride))
    rows = [None] * (flags[-1].bit_length() + 1)
    rows[2 * width - 1::width] = zip(flags, spans)
    ROWS[length] = rows
    return rows


def shortest(start, end, block, size):
    if start == end:
        return 0
    length = len(start)
    stride = length + 1
    # A score is 9 - distance, or 17 - distance for ten-letter words.
    # The initial bias must be nonnegative even when no letters match.
    wide = int(length == 10)
    width = 4 + wide
    shift = width - 1
    guards = UNITS[wide] << shift
    units = guards >> (width * (500 - size))
    full = units << shift
    start_score = end_score = units * ((1 << shift) + 1 - length)
    increment = INCREMENTS[wide]
    repeated = COMPLEMENTS[wide]
    masks = []
    step = 2 * stride
    pack = int.from_bytes
    even, odd = EVEN, ODD
    low_even, low_odd = LOW_EVEN, LOW_ODD
    for p, letter in enumerate(end):
        # Split ASCII 97..122 into a three-bit digit and a group (12..15).
        # Align each digit immediately below its guard bit.
        if wide:
            value = int(block[p - stride::-stride].translate(ENCODE), 32)
            column = (value & WIDE_LOW) << 1
            top = value & guards
            mid = (value << 1) & guards
        else:
            a = pack(block[p::step], 'little')
            b = pack(block[p + stride::step], 'little') << 4
            column = (a & low_even) | (b & low_odd)
            mid = (a & even) | (b & odd)
            top = ((a >> 1) & even) | ((b >> 1) & odd)
        # Unused slots below 'a' hold the column and four group masks.
        other = top ^ guards
        inv = mid ^ guards
        row = EMPTY.copy()
        row[0] = column
        row[12], row[13] = other & inv, other & mid
        row[14], row[15] = top & inv, top & mid
        masks.append(row)

        # XOR with the complemented digit gives 7 only on equality. Adding
        # one sets the guard exactly then, without carrying to another row.
        mask = (increment + (column ^ repeated[letter])) & row[letter >> 3]
        row[letter] = mask
        end_score += mask
        second = start[p]
        if second != letter:
            mask = (increment + (column ^ repeated[second])) & row[second >> 3]
            row[second] = mask
        start_score += mask

    # The high bit marks distances 0 and 1. Of these, only exact matches
    # have the low bit set. END must be present even for a one-step path.
    target = end_score & full
    finish = target & (end_score << shift)
    if not finish:
        return -1
    first = start_score & full
    if first & finish:
        return 1
    if first & target:
        return 2
    last = target ^ finish
    if not last:
        return -1
    left = full ^ first
    first ^= first & (start_score << shift)
    if not first:
        return -1
    right = full ^ target
    here = [(start, first, start_score)]
    there = [(end, last, end_score)]
    distance = 2
    rows = ROWS.get(length) or row_table(length, FLAGS[wide], width)

    # Each group shares a parent and its score. left and right are the
    # unvisited rows for the two sides, distance is the sum of their radii.
    following = []
    while True:
        if len(here) > len(there):
            here, there = there, here
            left, right = right, left
            target = full ^ right
        single = len(here) == 1
        for parent, group, base in here:
            while True:
                bit, span = rows[group.bit_length()]
                word = block[span]
                # Exactly one letter changed. Unroll the bounded scan.
                if word[0] != parent[0]:
                    p = 0
                elif word[1] != parent[1]:
                    p = 1
                elif word[2] != parent[2]:
                    p = 2
                elif word[3] != parent[3]:
                    p = 3
                elif word[4] != parent[4]:
                    p = 4
                elif word[5] != parent[5]:
                    p = 5
                elif word[6] != parent[6]:
                    p = 6
                elif word[7] != parent[7]:
                    p = 7
                elif word[8] != parent[8]:
                    p = 8
                else:
                    p = 9
                row = masks[p]
                letter = word[p]
                add = row[letter]
                if add is None:
                    add = (increment + (row[0] ^ repeated[letter])) & row[letter >> 3]
                    row[letter] = add
                # Unvisited rows differ from the parent at least twice.
                # Only a new match can bring them within one step.
                score = base + add
                found = score & left
                if found:
                    left ^= found
                    score -= row[parent[p]]
                    if group == bit:
                        if single:
                            # The entire layer was one word. Advance directly.
                            if found & target:
                                return distance + 1
                            distance += 1
                            parent, group, base = word, found, score
                            continue
                        following.append((word, found, score))
                        break
                    following.append((word, found, score))
                elif group == bit:
                    break
                single = False
                group ^= bit
        if not following:
            return -1
        distance += 1
        # The first intersection of the two BFS balls is a shortest path.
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
    # Search data is acyclic and released by reference counting.
    gc.disable()
    src = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    dst = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name, = (f for f in os.listdir(src) if f.endswith('.in'))
    with open(os.path.join(src, name), 'rb') as stream:
        result = solve(stream.read())
    with open(os.path.join(dst, name[:-3] + '.out'), 'wb') as stream:
        stream.write(result)


if __name__ == '__main__':
    main()
