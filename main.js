// Primitive Voting Simulation - Bifurcation Diagram (Optimized)

// Precomputed log factorials for binomial calculation
let logFactorials = null;

function initLogFactorials(maxN) {
    if (logFactorials && logFactorials.length > maxN) return;
    logFactorials = new Float64Array(maxN + 1);
    logFactorials[0] = 0;
    for (let i = 1; i <= maxN; i++) {
        logFactorials[i] = logFactorials[i - 1] + Math.log(i);
    }
}

// Fast binomial PMF using precomputed log factorials
function binomPMF(n, k, p) {
    if (k < 0 || k > n) return 0;
    if (p === 0) return k === 0 ? 1 : 0;
    if (p === 1) return k === n ? 1 : 0;

    const logCoeff = logFactorials[n] - logFactorials[k] - logFactorials[n - k];
    const logProb = logCoeff + k * Math.log(p) + (n - k) * Math.log(1 - p);
    return Math.exp(logProb);
}

// Precompute binomial PMF array for given n, p
function precomputePMF(n, p) {
    const pmf = new Float64Array(n + 1);
    for (let k = 0; k <= n; k++) {
        pmf[k] = binomPMF(n, k, p);
    }
    return pmf;
}

// Calculate E[vote] - E[abstain] for a B supporter
// OPTIMIZED: When pA = 1.0, all A supporters vote, so X = nA deterministically
function diffB_fast(nA, nB, pB, votingCost, losingCost) {
    // Since pA = 1.0, A派 votes = nA (deterministic)
    const x = nA;

    // Other B votes: Y ~ Binomial(nB-1, pB)
    const pmfY = precomputePMF(nB - 1, pB);

    let Evote = votingCost;
    let Eabstain = 0;

    for (let y = 0; y < nB; y++) {
        const py = pmfY[y];
        if (py < 1e-15) continue;

        // If I vote: y+1 votes for B vs x votes for A
        if (y + 1 < x) {
            Evote += losingCost * py;
        }

        // If I abstain: y votes for B vs x votes for A
        if (y < x) {
            Eabstain += losingCost * py;
        }
    }

    return Evote - Eabstain;
}

// Vectorized diff calculation for multiple p values
function diffB_vectorized(nA, nB, pValues, votingCost, losingCost) {
    const x = nA;
    const results = new Float64Array(pValues.length);

    for (let i = 0; i < pValues.length; i++) {
        const pB = pValues[i];
        const pmfY = precomputePMF(nB - 1, pB);

        let Evote = votingCost;
        let Eabstain = 0;

        for (let y = 0; y < nB; y++) {
            const py = pmfY[y];
            if (py < 1e-15) continue;

            if (y + 1 < x) Evote += losingCost * py;
            if (y < x) Eabstain += losingCost * py;
        }

        results[i] = Evote - Eabstain;
    }

    return results;
}

// Find max(E[vote] - E[abstain]) and check if equilibrium exists
function findMaxDiff_fast(nA, nB, votingCost, losingCost) {
    // Sample at multiple p values
    const pValues = [];
    for (let p = 0.1; p <= 0.9; p += 0.01) {
        pValues.push(p);
    }

    const diffs = diffB_vectorized(nA, nB, pValues, votingCost, losingCost);

    let maxVal = -Infinity;
    let bestP = 0.5;
    for (let i = 0; i < diffs.length; i++) {
        if (diffs[i] > maxVal) {
            maxVal = diffs[i];
            bestP = pValues[i];
        }
    }

    return { maxVal, bestP };
}

// Find bifurcation point using binary search
function findBifurcationPoint(R, votingCost, losingCost) {
    let lo = 2;
    let hi = 1000;

    // Check if equilibrium exists at lo
    {
        const nA = Math.max(1, Math.round(lo * R));
        const nB = Math.max(1, Math.round(lo * (1 - R)));
        initLogFactorials(nB);
        const { maxVal } = findMaxDiff_fast(nA, nB, votingCost, losingCost);
        if (maxVal < 0) return 2;
    }

    // Check if equilibrium still exists at hi
    {
        const nA = Math.max(1, Math.round(hi * R));
        const nB = Math.max(1, Math.round(hi * (1 - R)));
        initLogFactorials(nB);
        const { maxVal } = findMaxDiff_fast(nA, nB, votingCost, losingCost);
        if (maxVal >= 0) return hi;
    }

    // Binary search
    while (hi - lo > 1) {
        const mid = Math.floor((lo + hi) / 2);
        const nA = Math.max(1, Math.round(mid * R));
        const nB = Math.max(1, Math.round(mid * (1 - R)));
        initLogFactorials(nB);
        const { maxVal } = findMaxDiff_fast(nA, nB, votingCost, losingCost);

        if (maxVal >= 0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    return lo;
}

// Find equilibrium p_B values using vectorized approach
function findEquilibria_fast(nA, nB, votingCost, losingCost) {
    const equilibria = [];
    const step = 0.005;

    // Sample the difference function
    const pValues = [];
    for (let p = step; p <= 1 - step; p += step) {
        pValues.push(p);
    }

    const diffs = diffB_vectorized(nA, nB, pValues, votingCost, losingCost);

    // Find zero crossings
    for (let i = 1; i < diffs.length; i++) {
        const prevDiff = diffs[i - 1];
        const currDiff = diffs[i];

        if (prevDiff * currDiff < 0) {
            // Linear interpolation for crossing point
            const prevP = pValues[i - 1];
            const currP = pValues[i];
            const eq = prevP + (currP - prevP) * (-prevDiff) / (currDiff - prevDiff);

            // Stability: negative slope = attractor
            const slope = (currDiff - prevDiff) / (currP - prevP);
            const isAttractor = slope < 0;

            equilibria.push({ p: eq, isAttractor });
        }
    }

    return equilibria;
}

// Canvas and UI elements
const canvas = document.getElementById('bifurcationCanvas');
const ctx = canvas.getContext('2d');

const rateASlider = document.getElementById('rateA');
const votingCostSlider = document.getElementById('votingCost');
const losingCostSlider = document.getElementById('losingCost');

const rateAValue = document.getElementById('rateAValue');
const votingCostValue = document.getElementById('votingCostValue');
const losingCostValue = document.getElementById('losingCostValue');

const bifurcationPointEl = document.getElementById('bifurcationPoint');
const bifurcationInfoEl = document.getElementById('bifurcationInfo');
const statusEl = document.getElementById('status');

// Graph margins
const margin = { top: 40, right: 40, bottom: 60, left: 70 };
const graphWidth = canvas.width - margin.left - margin.right;
const graphHeight = canvas.height - margin.top - margin.bottom;

// Main drawing function
function drawDiagram() {
    const startTime = performance.now();

    const R = parseInt(rateASlider.value) / 1000;
    const votingCost = parseInt(votingCostSlider.value) / 10;
    const losingCost = parseInt(losingCostSlider.value) / 10;

    // Update value displays
    rateAValue.textContent = (R * 100).toFixed(1) + '%';
    votingCostValue.textContent = votingCost.toFixed(1);
    losingCostValue.textContent = losingCost.toFixed(1);

    statusEl.textContent = 'Calculating...';

    // Use requestAnimationFrame for smoother updates
    requestAnimationFrame(() => {
        // Initialize log factorials for max expected nB
        initLogFactorials(2000);

        // Step 1: Find bifurcation point
        const bifPoint = findBifurcationPoint(R, votingCost, losingCost);
        const maxN = bifPoint + 5;

        const bifA = Math.max(1, Math.round(bifPoint * R));
        const bifB = Math.max(1, Math.round(bifPoint * (1 - R)));
        bifurcationPointEl.textContent = `N = ${bifPoint}`;
        bifurcationInfoEl.textContent = `A = ${bifA}, B = ${bifB}`;

        // Step 2: Collect equilibrium data
        const attractorPoints = [];
        const repellerPoints = [];

        for (let N = 3; N <= maxN; N++) {
            const nA = Math.max(1, Math.round(N * R));
            const nB = Math.max(1, Math.round(N * (1 - R)));

            if (nA < 1 || nB < 2) continue;

            const equilibria = findEquilibria_fast(nA, nB, votingCost, losingCost);

            for (const eq of equilibria) {
                if (eq.isAttractor) {
                    attractorPoints.push({ N, p: eq.p });
                } else {
                    repellerPoints.push({ N, p: eq.p });
                }
            }
        }

        // Step 3: Draw the graph
        drawGraph(R, votingCost, losingCost, maxN, bifPoint, attractorPoints, repellerPoints);

        const elapsed = (performance.now() - startTime).toFixed(0);
        statusEl.textContent = `Done in ${elapsed}ms. Attractor: ${attractorPoints.length} pts, Repeller: ${repellerPoints.length} pts`;
    });
}

function drawGraph(R, votingCost, losingCost, maxN, bifPoint, attractorPoints, repellerPoints) {
    // Clear canvas
    ctx.fillStyle = '#0a0a1a';
    ctx.fillRect(0, 0, canvas.width, canvas.height);

    // Draw axes
    ctx.strokeStyle = '#555';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(margin.left, margin.top);
    ctx.lineTo(margin.left, canvas.height - margin.bottom);
    ctx.lineTo(canvas.width - margin.right, canvas.height - margin.bottom);
    ctx.stroke();

    // Draw grid
    ctx.strokeStyle = '#222';
    ctx.setLineDash([2, 4]);

    // Horizontal grid lines
    for (let p = 0; p <= 100; p += 20) {
        const y = margin.top + graphHeight * (1 - p / 100);
        ctx.beginPath();
        ctx.moveTo(margin.left, y);
        ctx.lineTo(canvas.width - margin.right, y);
        ctx.stroke();
    }

    // Vertical grid lines
    const nStep = Math.max(1, Math.ceil(maxN / 10));
    for (let n = 0; n <= maxN; n += nStep) {
        const x = margin.left + graphWidth * (n / maxN);
        ctx.beginPath();
        ctx.moveTo(x, margin.top);
        ctx.lineTo(x, canvas.height - margin.bottom);
        ctx.stroke();
    }

    ctx.setLineDash([]);

    // Draw axis labels
    ctx.fillStyle = '#aaa';
    ctx.font = '14px sans-serif';
    ctx.textAlign = 'center';

    // X-axis labels
    for (let n = 0; n <= maxN; n += nStep) {
        const x = margin.left + graphWidth * (n / maxN);
        ctx.fillText(n.toString(), x, canvas.height - margin.bottom + 20);
    }
    ctx.fillText('N (Total Population)', canvas.width / 2, canvas.height - 10);

    // Y-axis labels
    ctx.textAlign = 'right';
    for (let p = 0; p <= 100; p += 20) {
        const y = margin.top + graphHeight * (1 - p / 100);
        ctx.fillText(p + '%', margin.left - 10, y + 5);
    }

    // Y-axis title
    ctx.save();
    ctx.translate(15, canvas.height / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'center';
    ctx.fillText('Equilibrium p*_B', 0, 0);
    ctx.restore();

    // Draw bifurcation line
    if (bifPoint <= maxN) {
        const bifX = margin.left + graphWidth * (bifPoint / maxN);
        ctx.strokeStyle = '#888';
        ctx.lineWidth = 2;
        ctx.setLineDash([8, 4]);
        ctx.beginPath();
        ctx.moveTo(bifX, margin.top);
        ctx.lineTo(bifX, canvas.height - margin.bottom);
        ctx.stroke();
        ctx.setLineDash([]);

        ctx.fillStyle = '#aaa';
        ctx.font = 'bold 12px sans-serif';
        ctx.textAlign = 'center';
        ctx.fillText(`Bifurcation (N=${bifPoint})`, bifX, margin.top - 10);
    }

    // Helper to draw equilibrium line
    function drawEquilibriumLine(points, color, isDotted) {
        if (points.length === 0) return;

        points.sort((a, b) => a.N - b.N);

        ctx.strokeStyle = color;
        ctx.lineWidth = 3;
        ctx.setLineDash(isDotted ? [8, 6] : []);

        ctx.beginPath();
        let started = false;
        for (const pt of points) {
            const x = margin.left + graphWidth * (pt.N / maxN);
            const y = margin.top + graphHeight * (1 - pt.p);

            if (!started) {
                ctx.moveTo(x, y);
                started = true;
            } else {
                ctx.lineTo(x, y);
            }
        }
        ctx.stroke();
        ctx.setLineDash([]);
    }

    // Draw attractor (red solid)
    drawEquilibriumLine(attractorPoints, '#ff4444', false);

    // Draw repeller (blue dotted)
    drawEquilibriumLine(repellerPoints, '#4488ff', true);

    // Title
    ctx.fillStyle = '#fff';
    ctx.font = 'bold 16px sans-serif';
    ctx.textAlign = 'center';
    ctx.fillText(
        `Bifurcation Diagram (R=${(R * 100).toFixed(1)}%, c=${votingCost.toFixed(1)}, L=${losingCost.toFixed(1)})`,
        canvas.width / 2, 25
    );
}

// Debounced event handler
let debounceTimer;
function debouncedDraw() {
    clearTimeout(debounceTimer);
    debounceTimer = setTimeout(drawDiagram, 50);
}

rateASlider.addEventListener('input', debouncedDraw);
votingCostSlider.addEventListener('input', debouncedDraw);
losingCostSlider.addEventListener('input', debouncedDraw);

// Initial draw
drawDiagram();
