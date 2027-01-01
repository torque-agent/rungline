"""Shortest word ladders by bidirectional BFS with packed match counts."""

import os
from struct import Struct

# CPython caches integers for all unsigned bytes. Check that both byte
# iteration and struct unpacking use the same objects before comparing
# them by identity. On other implementations, intern the bytes ourselves.
UNPACK = [Struct(f'{i}B').unpack_from for i in range(11)]

_letters = b'abcdefghijklmnopqrstuvwxyz'
if not all(a is b for a, b in zip(_letters, Struct('26B').unpack(_letters))):
    _codes = tuple(range(256))

    def canonical(length):
        def unpack(block, offset):
            return tuple(_codes[c] for c in block[offset:offset + length])
        return unpack

    UNPACK = [canonical(i) for i in range(11)]

# Encode ASCII a-z as their low five bits (1..26) in base 32.
ENCODE = bytes.maketrans(b'abcdefghijklmnopqrstuvwxyz', b'123456789abcdefghijklmnopq')


def tables(bits):
    guard = 1 << (bits - 1)
    units = ((1 << (bits * 500)) - 1) // ((1 << bits) - 1)
    # Round the complement width up. Group masks clip the padding.
    complements = []
    for n in range(50, 501, 50):
        ones = units >> (bits * (500 - n))
        complements.append([None] * 97 + [
            ones * (~c & (guard - 1)) for c in range(97, 123)
        ])
    sets = [None]
    for n in range(1, 501):
        ones = units >> (bits * (500 - n))
        high = ones * guard
        sets.append((ones, high, high - ones, high * guard, complements[(n - 1) // 50]))
    return sets


NARROW = tables(4)
WIDE = tables(5)
BYTE = ((1 << 2000) - 1) // 255
DIGITS = BYTE * 7
TAGS = BYTE * 24
UPPER_DIGITS = DIGITS << 4
UPPER_TAGS = TAGS << 4
FLAGS4 = [1 << (4 * i + 6) for i in range(500)]
FLAGS5 = [1 << (5 * i + 8) for i in range(500)]
ROWS = [None] * 11


def row_table(length):
    # Each flag's bit_length maps to the flag and its word's byte offset.
    stride = length + 1
    flags, bits = (FLAGS4, 4) if length < 10 else (FLAGS5, 5)
    rows = [None] * (flags[-1].bit_length() + 1)
    rows[2 * bits - 1::bits] = zip(flags, range(0, 500 * stride, stride))
    rows = tuple(rows)
    ROWS[length] = rows
    return rows


def shortest(start, end, block, size):
    if start == end:
        return 0
    if not size:
        return -1
    length = len(start)
    stride = length + 1
    unpack = UNPACK[length]
    # Scores start at the guard bit of each digit. With L <= 9,
    # 9 - distance fits in four bits. For L = 10 use 17 - distance.
    masks = [None] * length
    if length < 10:
        shift = 3
        ones, high, _, full, complement = NARROW[size]
        start_score = end_score = high * (9 - length)
        pack = int.from_bytes
        step = stride * 2
    else:
        shift = 4
        ones, high, low, full, complement = WIDE[size]
        start_score = end_score = high * (17 - length)
        encoded = block.translate(ENCODE)
        last_word = (size - 1) * stride

    for p, letter in enumerate(start):
        row = [None] * 123
        if shift == 3:
            # Even and odd rows occupy consecutive nibbles of one byte.
            # high clips the unused upper nibble when size is odd.
            a = pack(block[p::step], 'little')
            b = pack(block[p + stride::step], 'little') << 4
            row[0] = lower = (a & DIGITS) | (b & UPPER_DIGITS)
            mid = (tags := (a & TAGS) | (b & UPPER_TAGS)) & high
            top = (tags >> 1) & high
            both = mid & top
            row[12] = high ^ (mid | top)
            row[13] = mid ^ both
            row[14] = top ^ both
            row[15] = both
        else:
            col = int(encoded[last_word + p::-stride], 32)
            row[0] = lower = col & low
            row[6] = high ^ (row_high := col & high)
            row[7] = row_high
        masks[p] = row
        # Equal low digits give all ones after XOR and carry into
        # the guard bit. The high group must also match.
        row[letter] = mask = ((lower ^ complement[letter]) + ones) & row[letter >> shift]
        start_score += mask
        other = end[p]
        if letter != other:
            row[other] = mask = ((lower ^ complement[other]) + ones) & row[other >> shift]
        end_score += mask

    # The top bit selects distances 0 and 1. Of these, only an exact
    # match has the low bit set. Exclude all copies of each endpoint.
    seen = start_score & full
    first = seen ^ ((start_score << shift) & seen)
    if not first:
        return -1

    target = end_score & full
    finish = (end_score << shift) & target
    if not finish:
        return -1
    if first & finish:
        return 1
    last = target ^ finish
    if not last:
        return -1
    if first & last:
        return 2
    left = full ^ seen
    right = full ^ target

    # Each group shares a parent and its packed score. Left and right
    # mark unvisited words, and target is the opposite visited set.
    here = [(unpack(start, 0), first, start_score)]
    there = [(unpack(end, 0), last, end_score)]
    distance = 2
    rows = ROWS[length] or row_table(length)
    following = []
    other_count = 1
    while True:
        count = len(here)
        if count > other_count:
            count, other_count = other_count, count
            here, there = there, here
            left, right = right, left
            target = full ^ right
        # A single group can contain many siblings. Advance in place
        # only while its highest flag is the entire frontier.
        if count == 1:
            parent, group, base = here[0]
            while True:
                bit, offset = rows[group.bit_length()]
                if bit != group:
                    break
                word = unpack(block, offset)
                # Exactly one position differs. The first mismatch always
                # stops the comparison before we read past a short word.
                p = (0 if word[0] is not parent[0] else
                     1 if word[1] is not parent[1] else
                     2 if word[2] is not parent[2] else
                     3 if word[3] is not parent[3] else
                     4 if word[4] is not parent[4] else
                     5 if word[5] is not parent[5] else
                     6 if word[6] is not parent[6] else
                     7 if word[7] is not parent[7] else
                     8 if word[8] is not parent[8] else 9)
                letter = word[p]
                row = masks[p]
                add = row[letter]
                if add is None:
                    row[letter] = add = ((row[0] ^ complement[letter]) + ones) & row[letter >> shift]

                # Unvisited words differ from the parent at least twice.
                # Only gaining a new match can reveal another neighbor.
                score = base + add
                found = score & left
                if not found:
                    return -1
                if found & target:
                    return distance + 1
                left ^= found
                distance += 1
                group, base = found, score - row[parent[p]]
                parent = word
            here[0] = (parent, group, base)

        # The general path checks for contact once per layer.
        for parent, group, base in here:
            while True:
                bit, offset = rows[group.bit_length()]
                word = unpack(block, offset)
                # Exactly one position differs. The first mismatch always
                # stops the comparison before we read past a short word.
                p = (0 if word[0] is not parent[0] else
                     1 if word[1] is not parent[1] else
                     2 if word[2] is not parent[2] else
                     3 if word[3] is not parent[3] else
                     4 if word[4] is not parent[4] else
                     5 if word[5] is not parent[5] else
                     6 if word[6] is not parent[6] else
                     7 if word[7] is not parent[7] else
                     8 if word[8] is not parent[8] else 9)
                letter = word[p]
                row = masks[p]
                add = row[letter]
                if add is None:
                    row[letter] = add = ((row[0] ^ complement[letter]) + ones) & row[letter >> shift]

                # Unvisited words differ from the parent at least twice.
                # Only gaining a new match can reveal another neighbor.
                score = base + add
                found = score & left
                if found:
                    # The two balls were disjoint before this layer.
                    # First contact attains the next possible distance.
                    left ^= found
                    following.append((word, found, score - row[parent[p]]))
                if bit == group:
                    break
                group ^= bit
        if not following:
            return -1
        distance += 1
        if left & target != target:
            return distance
        here, following = following, []


def solve(data):
    pos = data.find(b'\n') + 1
    answers = []
    total = len(data)
    while pos < total:
        stop = data.find(b'\n', pos)
        start, end, count = data[pos:stop].split()
        size = int(count)
        stop += 1
        pos = stop + size * (len(start) + 1)
        answers.append(str(shortest(start, end, data[stop:pos], size)))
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
