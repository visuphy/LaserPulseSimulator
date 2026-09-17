'use strict';

const { test } = require('node:test');
const assert = require('node:assert/strict');
const M = require('../pulse-math.js');
const defaults = { mode: 'gaussian', center: 10, bandwidth: 2, phi0: 0, phi1: 0, phi2: 0, phi3: 0, points: [] };
const parameters = changes => ({ ...defaults, ...changes });
function close(actual, expected, tolerance = 1e-5) {
    assert.ok(Math.abs(actual - expected) <= tolerance, `${actual} differs from ${expected} by more than ${tolerance}`);
}
function calculate(p, times, options) {
    return M.synthesize(M.sampleSpectrum(p, times[0], times[times.length - 1], options), times);
}
function analyticGaussian(p, t) {
    const a = 2 * Math.LN2 / p.bandwidth ** 2, b = p.phi2 / 2;
    const denominator = a * a + b * b, tau = t - p.phi1;
    const intensity = Math.exp(-tau * tau * a / (2 * denominator)) / (4 * Math.PI * Math.sqrt(denominator));
    const phase = p.phi0 - p.center * t + Math.atan2(b, a) / 2 - tau * tau * b / (4 * denominator);
    return { intensity, real: Math.sqrt(intensity) * Math.cos(phase),
        frequency: p.center + tau * b / (2 * denominator) };
}

test('exactly seven display waves span the intensity FWHM at every Gaussian bandwidth', () => {
    for (const bandwidth of [0.2, 2, 5]) {
        const waves = M.displayWaves(parameters({ bandwidth }));
        assert.equal(waves.length, 7);
        close(waves[0].omega, 10 - bandwidth / 2);
        close(waves[6].omega, 10 + bandwidth / 2);
        close(waves[0].amplitude, Math.SQRT1_2);
        close(waves[3].amplitude, 1);
    }
});

test('full-spectrum Gaussian synthesis matches the analytic field and intensity', () => {
    const p = parameters({ phi0: 0.7 });
    const times = M.linspace(-3, 3, 301), pulse = calculate(p, times);
    times.forEach((t, i) => {
        const expected = analyticGaussian(p, t);
        close(pulse.real[i], expected.real, 2e-5);
        close(pulse.intensity[i], expected.intensity, 2e-5);
        if (pulse.frequency[i] !== null) close(pulse.frequency[i], p.center, 1e-8);
    });
    const samples = M.sampleSpectrum(p, -20, 20);
    assert.ok(samples.samples.length > 2000);
    assert.ok(samples.min < p.center - p.bandwidth);
    close(Math.sqrt(M.gaussian(samples.max, p.center, p.bandwidth)), M.AMPLITUDE_CUTOFF, 1e-12);
});

test('Gaussian intensity has the correct transform-limited time-bandwidth product', () => {
    for (const bandwidth of [0.2, 2, 5]) {
        const p = parameters({ center: 20, bandwidth });
        const halfWidth = 2 * Math.LN2 / bandwidth;
        const pulse = calculate(p, [-halfWidth, 0, halfWidth]);
        close(pulse.intensity[0] / pulse.intensity[1], 0.5, 4e-5);
        close(pulse.intensity[2] / pulse.intensity[1], 0.5, 4e-5);
    }
});

test('positive and negative GDD match the analytic chirp and broadened envelope', () => {
    for (const phi2 of [-4, -1, 1, 4]) {
        const p = parameters({ phi1: 1.4, phi2 });
        const times = M.linspace(-5, 7, 401), pulse = calculate(p, times);
        times.forEach((t, i) => {
            const expected = analyticGaussian(p, t);
            close(pulse.real[i], expected.real, 2e-5);
            close(pulse.intensity[i], expected.intensity, 2e-5);
            if (expected.intensity > 1e-3) close(pulse.frequency[i], expected.frequency, 0.002);
        });
    }
});

test('constant phase leaves intensity and frequency unchanged; group delay shifts the pulse', () => {
    const times = M.linspace(-4, 4, 201);
    const base = calculate(parameters({}), times);
    const rotated = calculate(parameters({ phi0: 1.3 }), times);
    const delayed = calculate(parameters({ phi1: 2 }), times.map(t => t + 2));
    times.forEach((_, i) => {
        close(rotated.intensity[i], base.intensity[i], 1e-12);
        close(delayed.intensity[i], base.intensity[i], 1e-12);
        if (base.frequency[i] !== null) close(rotated.frequency[i], base.frequency[i], 1e-8);
    });
});

test('integration converges with maximum GDD and TOD, including positive-frequency truncation', () => {
    for (const center of [0.1, 10]) {
        const p = parameters({ center, bandwidth: 5, phi1: 5, phi2: 4, phi3: 12 });
        const times = M.linspace(-20, 20, 161);
        const pulse = calculate(p, times);
        const reference = calculate(p, times, { resolution: 8192, cutoff: 1e-6 });
        times.forEach((_, i) => {
            close(pulse.real[i], reference.real[i], 0.0001);
            close(pulse.intensity[i], reference.intensity[i], 0.0001);
        });
        assert.ok(M.sampleSpectrum(p, -20, 20).min >= 0);
    }
});

test('custom spectrum has finite support and the correct centroid and outer FWHM', () => {
    const points = [{ x: 2, y: 0 }, { x: 3, y: 1 }, { x: 4, y: 0 }, { x: 7, y: 1 }, { x: 8, y: 0 }];
    const props = M.customProperties(points, 5);
    close(props.min, 2.5); close(props.max, 7.5);
    const waves = M.displayWaves(parameters({ mode: 'custom', points }));
    assert.equal(waves.length, 7);
    close(waves[0].omega, 2.5); close(waves[6].omega, 7.5);
    const flat = [{ x: 3, y: 1 }, { x: 7, y: 1 }];
    close(M.customProperties(flat, 0).center, 5);
    close(M.customValue(2, flat), 0); close(M.customValue(8, flat), 0);
});

test('a rectangular custom spectrum produces the analytic sinc pulse and masks its zeros', () => {
    const p = parameters({ mode: 'custom', points: [{ x: 3, y: 1 }, { x: 7, y: 1 }], center: 5 });
    const times = M.linspace(-Math.PI, Math.PI, 401), pulse = calculate(p, times);
    times.forEach((t, i) => {
        const envelope = Math.abs(t) < 1e-10 ? 2 / Math.PI : Math.sin(2 * t) / (Math.PI * t);
        close(pulse.real[i], envelope * Math.cos(5 * t), 1e-8);
        close(pulse.intensity[i], envelope ** 2, 1e-8);
    });
    assert.equal(pulse.frequency[0], null);
    assert.equal(pulse.frequency[100], null);
    close(pulse.frequency[200], 5, 1e-8);
});

test('empty custom spectra yield zero fields, seven flat display waves, and no frequency', () => {
    const p = parameters({ mode: 'custom', points: [{ x: 0, y: 0 }, { x: 12, y: 0 }] });
    const pulse = calculate(p, M.linspace(-20, 20, 801));
    assert.equal(M.displayWaves(p).length, 7);
    assert.ok(pulse.real.every(value => value === 0));
    assert.ok(pulse.intensity.every(value => value === 0));
    assert.ok(pulse.frequency.every(value => value === null));
});

test('weak Gaussian tails are masked and time sampling resolves E squared', () => {
    const p = parameters({}), times = M.timeGrid(-20, 20, 20), pulse = calculate(p, times);
    assert.equal(pulse.frequency[0], null);
    assert.equal(pulse.frequency[pulse.frequency.length - 1], null);
    assert.ok(times[1] - times[0] <= Math.PI / (16 * 20));
    // A very wide range is capped rather than rejected, so it still returns a grid.
    const wide = M.timeGrid(-1e8, 1e8, 20);
    assert.ok(wide.length <= 20001 && wide[0] === -1e8 && wide[wide.length - 1] === 1e8);
});

test('spectral integration weights preserve pulse energy under changes in chirp', () => {
    const times = M.linspace(-20, 20, 4001), dt = times[1] - times[0];
    const expected = defaults.bandwidth * Math.sqrt(Math.PI / (4 * Math.LN2)) / (2 * Math.PI);
    for (const phi2 of [0, 2]) {
        const pulse = calculate(parameters({ phi2 }), times);
        const energy = pulse.intensity.reduce((sum, value, i) => sum + value * (i === 0 || i === times.length - 1 ? 0.5 : 1), 0) * dt;
        close(energy, expected, 2e-6);
    }
});

test('custom cubic spectrum passes through the knots with continuous slopes and no overshoot', () => {
    const points = [{ x: 1, y: 0 }, { x: 1.4, y: 0.2 }, { x: 3, y: 1 }, { x: 3.2, y: 0.1 }, { x: 6, y: 0 }];
    const curve = M.createCustomCurve(points), value = x => M.customValue(x, points, curve);
    points.forEach(point => close(value(point.x), point.y, 1e-12));
    for (let i = 1; i < points.length; i++) {
        const a = points[i - 1], b = points[i];
        for (const x of M.linspace(a.x, b.x, 101)) {
            assert.ok(value(x) >= Math.min(a.y, b.y) - 1e-12);
            assert.ok(value(x) <= Math.max(a.y, b.y) + 1e-12);
        }
    }
    for (const point of points.slice(1, -1)) {
        const epsilon = 1e-7;
        const left = (value(point.x) - value(point.x - epsilon)) / epsilon;
        const right = (value(point.x + epsilon) - value(point.x)) / epsilon;
        close(left, right, 2e-5);
    }
    close((value(1 + 1e-7) - value(1)) / 1e-7, 0, 1e-5);
});

test('custom centroid and FWHM are calculated from the smooth curve', () => {
    const points = [{ x: 1, y: 0 }, { x: 2, y: 0.3 }, { x: 3, y: 1 }, { x: 6, y: 0 }];
    const curve = M.createCustomCurve(points), props = M.customProperties(points, 3, curve);
    close(M.customValue(props.min, points, curve), 0.5, 1e-10);
    close(M.customValue(props.max, points, curve), 0.5, 1e-10);
    let area = 0, moment = 0;
    const xs = M.linspace(1, 6, 10001);
    xs.forEach(x => { const y = M.customValue(x, points, curve); area += y; moment += x * y; });
    close(props.center, moment / area, 1e-7);
});

test('smooth custom integration clips at the actual cubic amplitude threshold and converges', () => {
    const p = parameters({ mode: 'custom', center: 4, phi2: 2,
        points: [{ x: 1, y: 0 }, { x: 2, y: 0.4 }, { x: 3.5, y: 1 }, { x: 5, y: 0.2 }, { x: 8, y: 0 }] });
    const spectrum = M.sampleSpectrum(p, -5, 5);
    close(Math.sqrt(M.customValue(spectrum.min, p.points)), M.AMPLITUDE_CUTOFF, 1e-8);
    close(Math.sqrt(M.customValue(spectrum.max, p.points)), M.AMPLITUDE_CUTOFF, 1e-8);
    const times = M.linspace(-5, 5, 201), pulse = M.synthesize(spectrum, times);
    const fine = calculate(p, times, { resolution: 8192, cutoff: 1e-6 });
    times.forEach((_, i) => { close(pulse.real[i], fine.real[i], 1e-5); close(pulse.intensity[i], fine.intensity[i], 1e-5); });
});

test('automatic time limits span ten pulse widths at every carrier frequency and chirp', () => {
    for (const changes of [{ center: 50, phi1: 3 }, { bandwidth: 0.2 }, { phi1: -8, phi2: 4 }]) {
        const p = parameters(changes), bounds = M.automaticTimeBounds(p);
        const a = 2 * Math.LN2 / p.bandwidth ** 2, b = p.phi2 / 2;
        const fwhm = 2 * Math.sqrt(2 * Math.LN2 * (a * a + b * b) / a);
        close(bounds.timeMax - bounds.timeMin, 10 * fwhm, fwhm * 0.02);
        close((bounds.timeMin + bounds.timeMax) / 2, p.phi1, fwhm * 0.01);
    }
    const fast = M.automaticTimeBounds(parameters({ center: 50 }));
    const slow = M.automaticTimeBounds(parameters({ center: 10 }));
    close(fast.timeMax - fast.timeMin, slow.timeMax - slow.timeMin, 1e-6);
});

test('measured intensity FWHM matches the analytic Gaussian width', () => {
    for (const changes of [{}, { bandwidth: 0.5 }, { phi2: 3, phi1: 2 }]) {
        const p = parameters(changes);
        const a = 2 * Math.LN2 / p.bandwidth ** 2, b = p.phi2 / 2;
        const expected = 2 * Math.sqrt(2 * Math.LN2 * (a * a + b * b) / a);
        const bounds = M.automaticTimeBounds(p);
        const times = M.linspace(bounds.timeMin, bounds.timeMax, 8001);
        const measured = M.intensityFWHM(times, calculate(p, times).intensity);
        close(measured.width, expected, expected * 0.002);
        close(measured.center, p.phi1, expected * 0.002);
    }
    assert.equal(M.intensityFWHM([0, 1], [0, 0]), null);
});

test('automatic fitting keeps ten measured widths for TOD and custom spectra', () => {
    const cases = [parameters({ phi3: 8 }), parameters({ mode: 'custom', center: 5,
        points: [{ x: 3, y: 1 }, { x: 7, y: 1 }] })];
    for (const p of cases) {
        const bounds = M.automaticTimeBounds(p);
        const width = bounds.timeMax - bounds.timeMin;
        const times = M.linspace(bounds.timeMin, bounds.timeMax, 4001);
        const pulse = calculate(p, times), peak = Math.max(...pulse.intensity);
        const above = times.filter((t, i) => pulse.intensity[i] >= peak / 2);
        const first = above[0], last = above[above.length - 1];
        close(width, 10 * (last - first), width * 0.02);
        close((first + last) / 2, (bounds.timeMin + bounds.timeMax) / 2, width * 0.01);
    }
});
