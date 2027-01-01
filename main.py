"""Shortest word ladders by bidirectional BFS with packed match counts."""

import os

# Encode ASCII a-z as their low five bits (1..26) in base 32.
ENCODE = bytes.maketrans(b'abcdefghijklmnopqrstuvwxyz', b'123456789abcdefghijklmnopq')
UNITS = ((1 << (5 * 500)) - 1) // 31
# Each complement has just enough 5-bit fields for its size bucket.
# Unused fields are clipped by the high-bit masks for this dictionary.
COMPLEMENTS = [
    [None] * 97 + [((1 << (5 * n)) - 1) // 31 * (15 - (c & 15)) for c in range(97, 123)]
    for n in range(50, 501, 50)
]
FLAGS = [1 << (5 * i + 8) for i in range(500)]
SETS = []
for n in range(501):
    y = UNITS >> (5 * (500-n))
    SETS.append((y, y << 4, y * 15, y << 8, COMPLEMENTS[(n - 1) // 50]))
EMPTY = [None] * 123
ROWS = [None] * 11
POSITIONS = [[None] + [length - 1 - (i >> 3) for i in range(length * 8)]
             for length in range(11)]


def row_table(length):
    # Index directly by bit_length() to get the flag and word slice.
    stride = length + 1
    stop = 500 * stride
    spans = map(slice, range(0, stop, stride), range(length, stop, stride))
    rows = [None] * (FLAGS[-1].bit_length() + 1)
    rows[9::5] = zip(FLAGS, spans)
    ROWS[length] = rows
    return rows


def shortest(start, end, block, size):
    if start == end:
        return 0
    if not size:
        return -1
    length = len(start)
    stride = length + 1

    pack = int.from_bytes
    position = POSITIONS[length]
    # The highest unequal bit is in the first unequal byte (big-endian).

    ones, high, low, full, complement = SETS[size]
    start_score = end_score = high * (17 - length)
    encoded = block.translate(ENCODE)
    last_word = (size - 1) * stride
    masks = [None] * length
    for p, letter in enumerate(start):
        # Reverse the column so word zero uses the least significant field.
        col = int(encoded[last_word + p::-stride], 32)
        row = EMPTY.copy()
        row[0] = col & low
        row[6] = high ^ (row_high := col & high)
        row[7] = row_high
        masks[p] = row
        # Only an equal low digit gives 15 after XOR and carries into
        # the guard bit. The group mask also requires the same high bit.
        row[letter] = mask = ((row[0] ^ complement[letter]) + ones) & row[letter >> 4]
        start_score += mask
        other = end[p]
        if letter != other:
            row[other] = mask = ((row[0] ^ complement[other]) + ones) & row[other >> 4]
        end_score += mask

    # The fields starting at bit 4 hold 17 - Hamming distance. The top
    # bit selects distances 0 and 1, and the low bit singles out 0.
    seen = start_score & full
    first = seen ^ ((start_score << 4) & seen)
    if not first:
        return -1

    target = end_score & full
    finish = (end_score << 4) & target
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
    here = [(start, pack(start), first, start_score)]
    there = [(end, pack(end), last, end_score)]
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
        single = count == 1
        for parent, code, group, base in here:
            while True:
                bit, span = rows[group.bit_length()]
                word = block[span]
                # Only the byte that changed can contribute a set bit.
                p = position[(code ^ (key := pack(word))).bit_length()]
                letter = word[p]
                if (add := (row := masks[p])[letter]) is None:
                    row[letter] = add = ((row[0] ^ complement[letter]) + ones) & row[letter >> 4]

                # Unvisited words differ from the parent at least twice.
                # Only gaining a new match can reveal another neighbor.
                if found := (score := base + add) & left:
                    # The two balls were disjoint before this layer.
                    # First contact attains the next possible distance.
                    left ^= found
                    if bit == group:
                        if single:
                            if found & target:
                                return distance + 1
                            distance += 1
                            group, base = found, score - row[parent[p]]
                            parent, code = word, key
                            continue
                        following.append((word, key, found, score - row[parent[p]]))
                        break
                    following.append((word, key, found, score - row[parent[p]]))
                elif bit == group:
                    break
                single = False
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
