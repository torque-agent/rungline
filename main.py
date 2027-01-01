"""Shortest word ladders by bidirectional BFS with packed match counts."""

import os


# Encode letters as base-32 digits. Their high bits double as the low
# bits of the score fields, avoiding a shift for every new letter mask.
ENCODE = bytes.maketrans(b'abcdefghijklmnopqrstuvwxyz', b'0123456789abcdefghijklmnop')
UNITS = ((1 << (5 * 500)) - 1) // 31
REPEATED = [None] * 97 + [UNITS * c for c in range(26)]
FLAGS = [1 << (5 * i + 8) for i in range(500)]
ROWS = {}


def row_table(length):
    # A frontier uses only the high bit of each field. Index directly by
    # bit_length() to get both the bit to clear and the slice for its word.
    stride = length + 1
    rows = [None] * (FLAGS[-1].bit_length() + 1)
    rows[9::5] = [(bit, slice(i * stride, i * stride + length))
                  for i, bit in enumerate(FLAGS)]
    ROWS[length] = rows
    return rows


def shortest(start, end, block, size):
    if start == end:
        return 0
    length = len(start)
    stride = length + 1
    # A full-length match cannot cross a newline or start within a word.
    goal = block.find(end) // stride
    if goal < 0:
        return -1
    if sum(x != y for x, y in zip(start, end)) == 1:
        return 1
    source = block.find(start) // stride

    # Scores start at bit 4. Each holds 17 - Hamming distance (7..17),
    # at most 18 during an update. Bit 8 flags a match for row zero.
    ones = UNITS >> (5 * (500 - size))
    high = ones << 4
    bias = high * (17 - length)
    full = high << 4
    left = full ^ FLAGS[source] if source >= 0 else full
    right = full ^ FLAGS[goal]

    # Reverse columns so row zero occupies the least significant field.
    columns = [int(block[p - stride::-stride].translate(ENCODE), 32)
               for p in range(length)]
    repeated = REPEATED
    masks = [[None] * 123 for _ in range(length)]

    def initial_score(word):
        score = bias
        for p, letter in enumerate(word):
            mask = masks[p][letter]
            if mask is None:
                diff = columns[p] ^ repeated[letter]
                # Setting bit 4 prevents borrowing. It survives subtraction
                # iff the low nibble is nonzero. Include the original bit
                # as well, so a difference of 16 cannot pass as zero.
                nonzero = ((diff | high) - ones) | diff
                mask = high ^ (nonzero & high)
                masks[p][letter] = mask
            score += mask
        return score

    # Each frontier groups newly visited words by their parent so the
    # whole group shares one score. left and right mark unvisited words.
    score = initial_score(start)
    first = score & left
    if not first:
        return -1
    left ^= first
    here = [(start, first, score)]
    score = initial_score(end)
    last = score & right
    if not last:
        return -1
    if first & last:
        return 2
    right ^= last
    there = [(end, last, score)]
    distance = 2
    rows = ROWS.get(length) or row_table(length)
    target = full ^ right

    while True:
        if len(here) > len(there):
            here, there = there, here
            left, right = right, left
            target = full ^ right
        single = len(here) == 1
        following = []
        for parent, group, base in here:
            while True:
                bit, span = rows[group.bit_length()]
                word = block[span]
                p = 0
                while word[p] == parent[p]:
                    p += 1
                row = masks[p]
                letter = word[p]
                add = row[letter]
                if add is None:
                    diff = columns[p] ^ repeated[letter]
                    nonzero = ((diff | high) - ones) | diff
                    add = high ^ (nonzero & high)
                    row[letter] = add
                # Every remaining word differs from the parent at least
                # twice. Only gaining a match can reveal a new neighbor.
                score = base + add
                found = score & left
                if found:
                    left ^= found
                    score -= row[parent[p]]
                    # One word was the entire layer. Its children form one
                    # group, so we can advance without allocating a new list.
                    if single and bit == group:
                        distance += 1
                        if found & target:
                            return distance
                        parent, group, base = word, found, score
                        continue
                    following.append((word, found, score))
                if group == bit:
                    break
                single = False
                group ^= bit
        if not following:
            return -1
        distance += 1
        # Before this layer the two BFS balls were disjoint, so every
        # first intersection has distance equal to the sum of their radii.
        if left | right != full:
            return distance
        here = following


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
