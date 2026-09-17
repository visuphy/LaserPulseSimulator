/* Fourier synthesis is independent of the seven illustrative waves and chart limits. */
(function (root) {
    'use strict';

    const AMPLITUDE_CUTOFF = 1e-4;
    const FREQUENCY_INTENSITY_CUTOFF = 1e-6;
    const DISPLAY_WAVE_COUNT = 7;
    const MAX_SPECTRAL_SAMPLES = 65536;
    const MAX_TIME_SAMPLES = 20001;
    const AUTO_TIME_FWHM_SPAN = 10; // Automatic time limits span this many pulse FWHM.

    function linspace(min, max, count) {
        return Array.from({ length: count }, (_, i) => min + (max - min) * i / (count - 1));
    }

    function gaussian(omega, center, fwhm) {
        return omega < 0 ? 0 : Math.exp(-4 * Math.LN2 * ((omega - center) / fwhm) ** 2);
    }

    function phase(omega, p) {
        const dw = omega - p.center;
        return p.phi0 + p.phi1 * dw + p.phi2 * dw * dw / 2 + p.phi3 * dw ** 3 / 6;
    }

    function groupDelay(omega, p) {
        const dw = omega - p.center;
        return p.phi1 + p.phi2 * dw + p.phi3 * dw * dw / 2;
    }

    // Monotone cubic Hermite interpolation: continuous first derivatives without
    // overshooting the nonnegative control points. End slopes flatten at support edges.
    function createCustomCurve(points) {
        const slopes = new Array(points.length).fill(0);
        for (let i = 1; i < points.length - 1; i++) {
            const before = points[i].x - points[i - 1].x, after = points[i + 1].x - points[i].x;
            const left = (points[i].y - points[i - 1].y) / before;
            const right = (points[i + 1].y - points[i].y) / after;
            if (left * right > 0) {
                const w1 = 2 * after + before, w2 = after + 2 * before;
                slopes[i] = (w1 + w2) / (w1 / left + w2 / right);
            }
        }
        const segments = points.slice(1).map((point, i) => {
            const previous = points[i], h = point.x - previous.x;
            return { x: previous.x, h, d: previous.y, endValue: point.y,
                c: h * slopes[i],
                b: 3 * (point.y - previous.y) - h * (2 * slopes[i] + slopes[i + 1]),
                a: 2 * (previous.y - point.y) + h * (slopes[i] + slopes[i + 1]) };
        });
        return { segments };
    }

    function segmentValue(segment, u) {
        return Math.max(0, ((segment.a * u + segment.b) * u + segment.c) * u + segment.d);
    }

    function segmentCrossing(segment, target) {
        if (segment.d === target) return segment.x;
        if (segment.endValue === target) return segment.x + segment.h;
        let low = 0, high = 1;
        const increasing = segment.endValue > segment.d;
        for (let i = 0; i < 48; i++) {
            const middle = (low + high) / 2;
            if ((segmentValue(segment, middle) < target) === increasing) low = middle;
            else high = middle;
        }
        return segment.x + (low + high) * segment.h / 2;
    }

    function customValue(omega, points, curve = createCustomCurve(points)) {
        if (points.length < 2 || omega < points[0].x || omega > points[points.length - 1].x) return 0;
        let left = 0;
        let right = points.length - 1;
        while (right - left > 1) {
            const middle = (left + right) >> 1;
            if (points[middle].x <= omega) left = middle;
            else right = middle;
        }
        const segment = curve.segments[left];
        return segmentValue(segment, (omega - segment.x) / segment.h);
    }

    function customProperties(points, fallbackCenter, curve = createCustomCurve(points)) {
        let area = 0, moment = 0, peak = 0;
        points.forEach(point => { peak = Math.max(peak, point.y); });
        for (const s of curve.segments) {
            const integral = s.a / 4 + s.b / 3 + s.c / 2 + s.d;
            area += s.h * integral;
            moment += s.x * s.h * integral + s.h ** 2 * (s.a / 5 + s.b / 4 + s.c / 3 + s.d / 2);
        }
        if (peak === 0 || area === 0) {
            return { center: fallbackCenter, min: Math.max(0, fallbackCenter - 0.1), max: fallbackCenter + 0.1, peak: 0 };
        }
        const half = peak / 2;
        let min = Infinity, max = -Infinity;
        for (const s of curve.segments) {
            if (Math.max(s.d, s.endValue) < half) continue;
            min = Math.min(min, s.d >= half ? s.x : segmentCrossing(s, half));
            max = Math.max(max, s.endValue >= half ? s.x + s.h : segmentCrossing(s, half));
        }
        return { center: moment / area, min, max, peak };
    }

    function spectrumValue(omega, p) {
        return p.mode === 'custom' ? customValue(omega, p.points, p.customCurve) : gaussian(omega, p.center, p.bandwidth);
    }

    function displayWaves(p) {
        const bounds = p.mode === 'custom' ? customProperties(p.points, p.center, p.customCurve) : {
            min: Math.max(0, p.center - p.bandwidth / 2), max: p.center + p.bandwidth / 2
        };
        return linspace(bounds.min, bounds.max, DISPLAY_WAVE_COUNT).map(omega => ({
            omega, amplitude: Math.sqrt(spectrumValue(omega, p)), phase: phase(omega, p)
        }));
    }

    // Time at which the intensity crosses `level`, interpolated just outside `index`.
    function crossingTime(times, values, index, direction, level) {
        const neighbor = index + direction;
        if (neighbor < 0 || neighbor >= times.length) return times[index];
        const drop = values[index] - values[neighbor];
        if (!(drop > 0)) return times[index];
        return times[index] + (values[index] - level) / drop * (times[neighbor] - times[index]);
    }

    // Width of the intensity profile at half maximum, between its outermost crossings.
    function intensityFWHM(times, intensity) {
        const peak = Math.max(...intensity);
        if (!(peak > 0)) return null;
        const half = peak / 2;
        const first = intensity.findIndex(value => value >= half);
        const last = intensity.findLastIndex(value => value >= half);
        const left = crossingTime(times, intensity, first, -1, half);
        const right = crossingTime(times, intensity, last, 1, half);
        return { first, last, width: right - left, center: (left + right) / 2 };
    }

    function automaticTimeBounds(p) {
        if (p.mode === 'custom' && !p.customCurve) p = { ...p, customCurve: createCustomCurve(p.points) };
        const intervals = integrationIntervals(p, 0.01);
        if (!intervals.length) return { timeMin: p.phi1 - 5, timeMax: p.phi1 + 5 };
        const properties = p.mode === 'custom' ? customProperties(p.points, p.center, p.customCurve) : null;
        const bandwidth = properties ? properties.max - properties.min : p.bandwidth;
        // Start beyond the spectral group-delay range, with room for the
        // transform-limited pulse. Then fit the *envelope*, not the carrier cycles.
        const delays = intervals.flatMap(([min, max]) => [groupDelay(min, p), groupDelay(max, p)]);
        if (p.phi3 !== 0) {
            const vertex = p.center - p.phi2 / p.phi3;
            if (intervals.some(([min, max]) => vertex >= min && vertex <= max)) delays.push(groupDelay(vertex, p));
        }
        const padding = 10 / Math.max(bandwidth, Number.EPSILON);
        let min = Math.min(...delays) - padding, max = Math.max(...delays) + padding;
        for (let attempt = 0; attempt < 7; attempt++) {
            const spectrum = sampleSpectrum(p, min, max);
            // Envelope sampling depends on bandwidth, not optical carrier frequency.
            const count = Math.min(4097, Math.max(1025, Math.ceil((max - min) * (spectrum.max - spectrum.min) * 4 / Math.PI) + 1));
            const times = linspace(min, max, count);
            const pulse = synthesize(spectrum, times);
            const measured = intensityFWHM(times, pulse.intensity);
            if (!measured) return { timeMin: min, timeMax: max };
            const guard = Math.ceil(count * 0.1);
            if (measured.first > guard && measured.last < count - 1 - guard) {
                // Show a fixed number of pulse widths, measured at half maximum.
                const fwhm = Math.max(measured.width, times[1] - times[0]);
                const halfWindow = fwhm * AUTO_TIME_FWHM_SPAN / 2;
                return { timeMin: measured.center - halfWindow, timeMax: measured.center + halfWindow };
            }
            const middle = (min + max) / 2, halfSpan = max - min;
            min = middle - halfSpan; max = middle + halfSpan;
        }
        throw new RangeError('The pulse tails extend beyond the automatic fitting range. Set wider manual time limits.');
    }

    function integrationIntervals(p, cutoff) {
        if (p.mode !== 'custom') {
            const radius = p.bandwidth * Math.sqrt(-Math.log(cutoff) / (2 * Math.LN2));
            const boundaries = linspace(Math.max(0, p.center - radius), p.center + radius, 65);
            return boundaries.slice(1).map((max, i) => [boundaries[i], max]);
        }
        const curve = p.customCurve || createCustomCurve(p.points);
        const peak = customProperties(p.points, p.center, curve).peak;
        if (!peak) return [];
        const threshold = peak * cutoff * cutoff;
        const intervals = [];
        for (const s of curve.segments) {
            if (Math.max(s.d, s.endValue) < threshold) continue;
            let min = s.x, max = s.x + s.h;
            if (s.d < threshold) min = segmentCrossing(s, threshold);
            if (s.endValue < threshold) max = segmentCrossing(s, threshold);
            if (max > min) intervals.push([Math.max(0, min), max]);
        }
        return intervals;
    }

    // Composite Simpson quadrature. The mesh resolves both the amplitude profile
    // and the fastest spectral phase rotation anywhere in the requested time view.
    function sampleSpectrum(p, timeMin, timeMax, options = {}) {
        if (p.mode === 'custom' && !p.customCurve) p = { ...p, customCurve: createCustomCurve(p.points) };
        const cutoff = options.cutoff || AMPLITUDE_CUTOFF;
        const intervals = integrationIntervals(p, cutoff);
        if (!intervals.length) return { samples: [], min: 0, max: 0, referenceAmplitude: 0 };
        const min = intervals[0][0], max = intervals[intervals.length - 1][1];
        const baseStep = (max - min) / (options.resolution || 2048);
        const samples = [];
        let referenceAmplitude = 0;
        for (const [start, end] of intervals) {
            const delays = [groupDelay(start, p), groupDelay(end, p)];
            if (p.phi3 !== 0) {
                const vertex = p.center - p.phi2 / p.phi3;
                if (vertex > start && vertex < end) delays.push(groupDelay(vertex, p));
            }
            const maxRotation = Math.max(...delays.flatMap(delay => [Math.abs(delay - timeMin), Math.abs(delay - timeMax)]));
            const step = Math.min(baseStep, maxRotation > 0 ? Math.PI / (4 * maxRotation) : baseStep);
            const count = Math.max(16, 2 * Math.ceil((end - start) / step / 2));
            if (samples.length + count + 1 > MAX_SPECTRAL_SAMPLES) {
                throw new RangeError('This range needs too many spectral samples. Narrow the time range or reduce the phase coefficients.');
            }
            const dw = (end - start) / count;
            for (let i = 0; i <= count; i++) {
                const omega = start + dw * i;
                const coefficient = (i === 0 || i === count) ? 1 : (i % 2 ? 4 : 2);
                const weight = Math.sqrt(spectrumValue(omega, p)) * coefficient * dw / (3 * 2 * Math.PI);
                samples.push({ omega, phase: phase(omega, p), weight });
                referenceAmplitude += weight;
            }
        }
        return { samples, min, max, referenceAmplitude };
    }

    function timeGrid(min, max, omegaMax) {
        // 16 samples per cycle of E²(t), whose highest angular frequency is 2ωmax.
        const ideal = Math.ceil((max - min) * omegaMax * 16 / Math.PI) + 1;
        // A very wide view undersamples the carrier rather than refusing to plot.
        const count = Number.isFinite(ideal)
            ? Math.min(Math.max(801, ideal), MAX_TIME_SAMPLES) : MAX_TIME_SAMPLES;
        return linspace(min, max, count);
    }

    function synthesize(spectrum, times) {
        if (spectrum.samples.length * times.length > 80000000) {
            throw new RangeError('This view needs too many calculations. Narrow the time range or reduce the phase coefficients.');
        }
        const real = new Float64Array(times.length), imaginary = new Float64Array(times.length);
        const momentReal = new Float64Array(times.length), momentImaginary = new Float64Array(times.length);
        const dt = times.length > 1 ? times[1] - times[0] : 0;
        for (const sample of spectrum.samples) {
            const rotation = -sample.omega * dt;
            const cosStep = Math.cos(rotation), sinStep = Math.sin(rotation);
            let cos = 0, sin = 0;
            for (let i = 0; i < times.length; i++) {
                // Re-anchor the recurrence periodically to avoid accumulated drift.
                if (i % 256 === 0) {
                    const angle = sample.phase - sample.omega * times[i];
                    cos = Math.cos(angle); sin = Math.sin(angle);
                }
                const re = sample.weight * cos, im = sample.weight * sin;
                real[i] += re; imaginary[i] += im;
                momentReal[i] += sample.omega * re; momentImaginary[i] += sample.omega * im;
                const nextCos = cos * cosStep - sin * sinStep;
                sin = sin * cosStep + cos * sinStep;
                cos = nextCos;
            }
        }
        const intensity = Array.from(real, (re, i) => re * re + imaginary[i] * imaginary[i]);
        const floor = spectrum.referenceAmplitude ** 2 * FREQUENCY_INTENSITY_CUTOFF;
        // With F = ∫ A exp(iΦ - iωt) dω/(2π), ωinst = -Im(F'/F).
        // Compute F' analytically from the frequency-weighted sum (no phase unwrap).
        const frequency = intensity.map((value, i) => value > floor && value > 0
            ? (real[i] * momentReal[i] + imaginary[i] * momentImaginary[i]) / value : null);
        return { real: Array.from(real), imaginary: Array.from(imaginary), intensity,
            envelope: intensity.map(Math.sqrt), fieldSquared: Array.from(real, value => value * value), frequency };
    }

    const api = { AMPLITUDE_CUTOFF, FREQUENCY_INTENSITY_CUTOFF, DISPLAY_WAVE_COUNT,
        linspace, gaussian, phase, createCustomCurve, customValue, customProperties, spectrumValue,
        displayWaves, automaticTimeBounds, intensityFWHM, sampleSpectrum, timeGrid, synthesize };
    if (typeof module !== 'undefined' && module.exports) module.exports = api;
    else root.PulseMath = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
