/*
 * Independent certificate for an eight-position all-one Ostrowski block.
 *
 * Run from the workspace root:
 *   node '新论文成稿/12_Ostrowski进位谱隙与共振/计算机检验/independent_robust_all_one.js'
 *
 * Requires Node.js 18 or later and no additional packages.
 * Enumerate both legal output words, recover every carry by a determinant
 * in the formal denominator basis, then split the parameter polygon by
 * the overlap lines. Geometry and margins use exact BigInt fractions.
 */

"use strict";

const LENGTH = 8;

function gcd(a, b) {
    a = a < 0n ? -a : a;
    b = b < 0n ? -b : b;
    while (b) [a, b] = [b, a % b];
    return a;
}

function fraction(n, d = 1n) {
    n = BigInt(n);
    d = BigInt(d);
    if (d === 0n) throw new Error("Zero denominator");
    if (d < 0n) [n, d] = [-n, -d];
    if (n === 0n) return [0n, 1n];
    const factor = gcd(n, d);
    return [n / factor, d / factor];
}

const add = (a, b) => fraction(a[0] * b[1] + b[0] * a[1], a[1] * b[1]);
const subtract = (a, b) => add(a, [-b[0], b[1]]);
const scale = (a, n) => fraction(a[0] * BigInt(n), a[1]);
const multiply = (a, b) => fraction(a[0] * b[0], a[1] * b[1]);
const divide = (a, b) => fraction(a[0] * b[1], a[1] * b[0]);

function compare(a, b) {
    const difference = a[0] * b[1] - b[0] * a[1];
    return difference < 0n ? -1 : difference > 0n ? 1 : 0;
}

const max = (a, b) => compare(a, b) > 0 ? a : b;
const min = (a, b) => compare(a, b) < 0 ? a : b;
const format = a => a.map(String).join("/");
const ZERO = fraction(0);
const FLOOR = fraction(1, 1000);
const RETAINED_FACTOR = fraction(499999, 500000);
const LEFT = fraction(1617, 1000);
const RIGHT = fraction(1619, 1000);

// Coefficients of a+b*r, with r=q_(l+1)/q_l. These are small integers.
const sumCoefficients = (a, b) => [a[0] + b[0], a[1] + b[1]];
const subtractCoefficients = (a, b) => [a[0] - b[0], a[1] - b[1]];
const scaleCoefficients = (a, n) => [a[0] * n, a[1] * n];
const evaluate = (a, r) => add(fraction(a[0]), scale(r, a[1]));

function denominatorCoefficients() {
    const q = [[1, 0], [0, 1]];
    for (let j = 2; j <= LENGTH + 1; j++) {
        q.push(sumCoefficients(q[j - 1], q[j - 2]));
    }
    return q;
}

function carryPairs() {
    // The bracket contains phi by the two integer square comparisons.
    const denominator = 10n ** 12n;
    const phiLow = 1618033988749n;
    const phiHigh = 1618033988750n;
    const five = 5n * denominator * denominator;
    if ((2n * phiLow - denominator) ** 2n >= five
        || (2n * phiHigh - denominator) ** 2n <= five) {
        throw new Error("The rational bracket must contain phi");
    }

    const pairs = [];
    for (let u = -3; u <= 3; u++) {
        for (let v = -7; v <= 7; v++) {
            let low = BigInt(u) * phiLow + BigInt(v) * denominator;
            let high = BigInt(u) * phiHigh + BigInt(v) * denominator;
            if (low > high) [low, high] = [high, low];

            const inside = 20n * low >= -31n * denominator
                && 4n * high <= 15n * denominator;
            const outside = 20n * high < -31n * denominator
                || 4n * low > 15n * denominator;

            if (!inside && !outside) throw new Error("Ambiguous carry membership");
            if (inside) pairs.push([u, v]);
        }
    }
    return pairs;
}

function wordData(previous, q) {
    const result = [];
    function visit(digits, last) {
        if (digits.length === LENGTH) {
            let tail = [0, 0];
            let digitSum = 0;
            const prefix = digits.map((digit, index) => {
                tail = sumCoefficients(tail, scaleCoefficients(q[LENGTH - 1 - index], digit));
                digitSum += digit;
                return tail;
            });
            result.push({digits, prefix, digitSum, tail, last});
            return;
        }
        visit([...digits, 0], 0);
        if (last === 0) visit([...digits, 1], 1);
    }
    visit([], previous);
    return result;
}

function carrySolvers(q) {
    return q.slice(0, LENGTH).map((lower, i) => {
        const upper = q[i + 1];
        const determinant = upper[0] * lower[1] - upper[1] * lower[0];
        if (Math.abs(determinant) !== 1) throw new Error("Nonunimodular carry basis");
        return remainder => [
            (remainder[0] * lower[1] - remainder[1] * lower[0]) / determinant,
            (upper[0] * remainder[1] - upper[1] * remainder[0]) / determinant,
        ];
    });
}

function height(shape, [r, t]) {
    const sum = add(evaluate(shape.sum, r), t);
    const x = evaluate(shape.x, r);
    const y = evaluate(shape.y, r);
    return max(ZERO, subtract(min(x, sum), max(ZERO, subtract(sum, y))));
}

function possibleWidth(shape, vertices) {
    let aboveZero = false;
    let belowTotalLength = false;
    for (const [r, t] of vertices) {
        const sum = add(evaluate(shape.sum, r), t);
        aboveZero ||= compare(sum, ZERO) > 0;
        belowTotalLength ||= compare(sum, evaluate(sumCoefficients(shape.x, shape.y), r)) < 0;
    }
    return aboveZero && belowTotalLength;
}

function phaseWitnesses(paths) {
    const frequencyGroups = new Map();
    const stride = 2 * LENGTH + 2;
    for (let j = 0; j < paths.length; j++) {
        const [a, b, d, e] = paths[j];
        for (let k = 0; k <= j; k++) {
            const [p, q, f, g] = paths[k];
            const index = a + p + "," + (b + q);
            if (!frequencyGroups.has(index)) frequencyGroups.set(index, new Set());
            frequencyGroups.get(index).add((d + f) * stride + e + g);
        }
    }

    const found = [false, false];
    for (const signatures of frequencyGroups.values()) {
        for (const sig of signatures) {
            found[0] ||= signatures.has(sig + stride);
            found[1] ||= signatures.has(sig + 1);
        }
    }
    return found;
}

function outputColumns(start, word, xWords, yWords, solvers, allowed, domain) {
    const result = new Map();
    const short = [-1, 1];
    const long = [1, 0];
    for (const x of xWords) {
        for (const y of yWords) {
            let u, v;
            let legal = true;
            for (let k = 0; k < LENGTH; k++) {
                const remainder = subtractCoefficients(
                    sumCoefficients(start, word.prefix[k]),
                    sumCoefficients(x.prefix[k], y.prefix[k]),
                );
                [u, v] = solvers[LENGTH - 1 - k](remainder);
                if (!allowed.has(u + "," + v)) {
                    legal = false;
                    break;
                }
            }
            if (!legal) continue;

            const index = [u, v, x.last, y.last].join(",");
            if (!result.has(index)) {
                const shape = {sum: [v, u], x: x.last ? short : long, y: y.last ? short : long};
                result.set(index, {shape, paths: [], possible: possibleWidth(shape, domain)});
            }
            const column = result.get(index);
            if (column.possible) column.paths.push([...x.tail, x.digitSum, y.digitSum]);
        }
    }
    return [...result.values()].filter(column => column.possible).map(column => ({
        shape: column.shape,
        count: column.paths.length,
        flags: phaseWitnesses(column.paths),
    }));
}

const samePoint = (a, b) => compare(a[0], b[0]) === 0 && compare(a[1], b[1]) === 0;

function clip(polygon, values, side) {
    const output = [];
    function push(point) {
        if (output.length === 0 || !samePoint(point, output.at(-1))) output.push(point);
    }
    for (let i = 0; i < polygon.length; i++) {
        const j = (i + 1) % polygon.length;
        const a = values[i];
        const b = values[j];
        if (a[0] * side >= 0n) push(polygon[i]);
        if (a[0] * b[0] < 0n) {
            const fractionAlongEdge = divide(a, subtract(a, b));
            push(polygon[i].map((coordinate, k) => add(
                coordinate,
                multiply(fractionAlongEdge, subtract(polygon[j][k], coordinate)),
            )));
        }
    }
    if (samePoint(output[0], output.at(-1))) output.pop();
    if (output.length < 3) throw new Error("Degenerate split");
    return output;
}

function partitionByOverlapLines(domain, shapes) {
    const forms = new Map();
    for (const shape of shapes) {
        const thresholds = [[0, 0], shape.x, shape.y, sumCoefficients(shape.x, shape.y)];
        for (const threshold of thresholds) {
            const form = subtractCoefficients(shape.sum, threshold);
            forms.set(form.join(","), form);
        }
    }

    let polygons = [domain];
    for (const form of forms.values()) {
        const next = [];
        for (const polygon of polygons) {
            const values = polygon.map(([r, t]) => add(evaluate(form, r), t));
            if (values.some(value => value[0] > 0n) && values.some(value => value[0] < 0n)) {
                next.push(clip(polygon, values, 1n), clip(polygon, values, -1n));
            } else {
                next.push(polygon);
            }
        }
        polygons = next;
    }
    return polygons;
}

function verify() {
    const q = denominatorCoefficients();
    const carries = carryPairs();
    const allowed = new Set(carries.map(carry => carry.join(",")));
    const solvers = carrySolvers(q);
    const legal = [wordData(0, q), wordData(1, q)];
    let minimum = null;
    let location = null;
    let sourceWordPairs = 0;
    let polygonsChecked = 0;

    for (const word of legal[0]) {
        const ceiling = word.last ? [-1, 1] : [1, 0];
        const domain = [[LEFT, ZERO], [RIGHT, ZERO], [RIGHT, evaluate(ceiling, RIGHT)],
                        [LEFT, evaluate(ceiling, LEFT)]];
        for (const [u, v] of carries) {
            for (const p of [0, 1]) {
                for (const pPrime of [0, 1]) {
                    const carry = sumCoefficients(scaleCoefficients(q[LENGTH + 1], u),
                                                  scaleCoefficients(q[LENGTH], v));
                    const source = {sum: sumCoefficients(carry, word.tail),
                                    x: q[LENGTH - p], y: q[LENGTH - pPrime]};
                    if (!possibleWidth(source, domain)) continue;
                    sourceWordPairs++;

                    const columns = outputColumns(carry, word, legal[p], legal[pPrime],
                                                  solvers, allowed, domain);
                    const polygons = partitionByOverlapLines(domain, [
                        source, ...columns.map(column => column.shape),
                    ]);
                    for (const polygon of polygons) {
                        const inside = [0, 1].map(i => divide(
                            polygon.reduce((total, vertex) => add(total, vertex[i]), ZERO),
                            fraction(polygon.length),
                        ));
                        if (height(source, inside)[0] === 0n) continue;
                        polygonsChecked++;
                        const active = columns.filter(column => height(column.shape, inside)[0] > 0n);

                        for (const vertex of polygon) {
                            const input = height(source, vertex);
                            const blockScale = evaluate(q[LENGTH], vertex[0]);
                            const bound = multiply(RETAINED_FACTOR, add(input, multiply(FLOOR, blockScale)));
                            let unsigned = ZERO;
                            let count = 0;
                            const reductions = [ZERO, ZERO];
                            for (const column of active) {
                                const width = height(column.shape, vertex);
                                unsigned = add(unsigned, scale(width, column.count));
                                count += column.count;
                                for (const axis of [0, 1]) {
                                    if (column.flags[axis]) reductions[axis] = add(reductions[axis], width);
                                }
                            }
                            if (compare(unsigned, input) > 0) throw new Error("Unsigned width fails");

                            for (const axis of [0, 1]) {
                                const margin = add(
                                    subtract(bound, add(unsigned, scale(FLOOR, count))),
                                    divide(reductions[axis], fraction(4)),
                                );
                                if (minimum === null || compare(margin, minimum) < 0) {
                                    minimum = margin;
                                    location = {state: [u, v, p, pPrime], word: word.digits,
                                                r: format(vertex[0]), t: format(vertex[1]), axis};
                                }
                                if (margin[0] < 0n) {
                                    throw new Error("Negative margin at " + JSON.stringify(location));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (carries.length * 4 !== 140 || legal[0].length !== 55 || polygonsChecked !== 4695
        || minimum === null || compare(minimum, fraction(1960517043n, 500000000000n)) !== 0) {
        throw new Error("Certificate coverage or minimum differs from the frozen values");
    }
    console.log(JSON.stringify({
        states: carries.length * 4,
        targetWords: legal[0].length,
        sourceWordPairs,
        polygonsChecked,
        minimumMargin: format(minimum),
        location,
    }, null, 2));
}

verify();

