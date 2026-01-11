// Primitive Voting Simulation - Bifurcation Diagram

// Memoized binomial coefficient calculation
const binomCache = new Map();

function binomCoeff(n, k) {
    if (k < 0 || k > n) return 0;
    if (k === 0 || k === n) return 1;

    const key = `${n},${k}`;
    if (binomCache.has(key)) return binomCache.get(key);

    // Use symmetry for efficiency
    if (k > n - k) k = n - k;

    let result = 1;
    for (let i = 0; i < k; i++) {
        result = result * (n - i) / (i + 1);
    }

    binomCache.set(key, result);
    return result;
}

// Binomial PMF
function binomPMF(n, k, p) {
    if (k < 0 || k > n) return 0;
    if (p === 0) return k === 0 ? 1 : 0;
    if (p === 1) return k === n ? 1 : 0;

    const coeff = binomCoeff(n, k);

    // Use log for numerical stability with large n
    if (n > 100) {
        const logProb = Math.log(coeff) + k * Math.log(p) + (n - k) * Math.log(1 - p);
        return Math.exp(logProb);
    }

    return coeff * Math.pow(p, k) * Math.pow(1 - p, n - k);
}

// Calculate E[vote] - E[abstain] for a B supporter
// nA: number of A supporters
// nB: number of B supporters
// pA: voting probability of A (assume 1.0)
// pB: voting probability of B
// votingCost: cost of voting (negative, e.g., -1)
// losingCost: cost of losing (negative, e.g., -10)
function diffB(nA, nB, pA, pB, votingCost, losingCost) {
    let Evote = votingCost;
    let Eabstain = 0;

    // A votes: all nA people vote with probability pA
    // Other B votes: nB-1 people vote with probability pB

    for (let x = 0; x <= nA; x++) {
        const px = binomPMF(nA, x, pA);
        if (px < 1e-15) continue;

        for (let y = 0; y < nB; y++) {
            const py = binomPMF(nB - 1, y, pB);
            if (py < 1e-15) continue;

            const prob = px * py;

            // If I vote: y+1 votes for B vs x votes for A
            // Lose if y+1 < x
            if (y + 1 < x) {
                Evote += losingCost * prob;
            }

            // If I abstain: y votes for B vs x votes for A
            // Lose if y < x
            if (y < x) {
                Eabstain += losingCost * prob;
            }
        }
    }

    return Evote - Eabstain;
}

// Find max(E[vote] - E[abstain]) over p_B in [0.1, 0.9]
function findMaxDiff(nA, nB, pA, votingCost, losingCost) {
    let maxVal = -Infinity;
    let bestP = 0.5;

    // Coarse search
    for (let p = 0.1; p <= 0.9; p += 0.02) {
        const d = diffB(nA, nB, pA, p, votingCost, losingCost);
        if (d > maxVal) {
            maxVal = d;
            bestP = p;
        }
    }

    // Fine search around best
    for (let p = Math.max(0.05, bestP - 0.05); p <= Math.min(0.95, bestP + 0.05); p += 0.005) {
        const d = diffB(nA, nB, pA, p, votingCost, losingCost);
        if (d > maxVal) {
            maxVal = d;
            bestP = p;
        }
    }

    return { maxVal, bestP };
}

// Find bifurcation point: largest N where equilibrium exists
function findBifurcationPoint(R, votingCost, losingCost) {
    // Binary search for bifurcation point
    let lo = 2;
    let hi = 1000;

    // First check if equilibrium exists at lo
    {
        const nA = Math.max(1, Math.round(lo * R));
        const nB = Math.max(1, Math.round(lo * (1 - R)));
        const { maxVal } = findMaxDiff(nA, nB, 1.0, votingCost, losingCost);
        if (maxVal < 0) {
            return 2; // No equilibrium even at N=2
        }
    }

    // Check if equilibrium still exists at hi
    {
        const nA = Math.max(1, Math.round(hi * R));
        const nB = Math.max(1, Math.round(hi * (1 - R)));
        const { maxVal } = findMaxDiff(nA, nB, 1.0, votingCost, losingCost);
        if (maxVal >= 0) {
            return hi; // Equilibrium exists even at N=1000
        }
    }

    // Binary search
    while (hi - lo > 1) {
        const mid = Math.floor((lo + hi) / 2);
        const nA = Math.max(1, Math.round(mid * R));
        const nB = Math.max(1, Math.round(mid * (1 - R)));
        const { maxVal } = findMaxDiff(nA, nB, 1.0, votingCost, losingCost);

        if (maxVal >= 0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }

    return lo;
}

// Find equilibrium p_B values (where E[vote] - E[abstain] = 0)
function findEquilibria(nA, nB, pA, votingCost, losingCost) {
    const equilibria = [];
    const step = 0.01;

    // Sample the difference function
    const samples = [];
    for (let p = 0.01; p <= 0.99; p += step) {
        samples.push({ p, diff: diffB(nA, nB, pA, p, votingCost, losingCost) });
    }

    // Find zero crossings
    for (let i = 1; i < samples.length; i++) {
        const prev = samples[i - 1];
        const curr = samples[i];

        if (prev.diff * curr.diff < 0) {
            // Binary search for exact crossing
            let lo = prev.p;
            let hi = curr.p;
            let loDiff = prev.diff;

            for (let j = 0; j < 20; j++) {
                const mid = (lo + hi) / 2;
                const midDiff = diffB(nA, nB, pA, mid, votingCost, losingCost);

                if (loDiff * midDiff < 0) {
                    hi = mid;
                } else {
                    lo = mid;
                    loDiff = midDiff;
                }
            }

            const eq = (lo + hi) / 2;

            // Determine stability by checking slope
            // If slope at crossing is negative: stable (attractor)
            // If slope at crossing is positive: unstable (repeller)
            const eps = 0.005;
            const d1 = diffB(nA, nB, pA, eq - eps, votingCost, losingCost);
            const d2 = diffB(nA, nB, pA, eq + eps, votingCost, losingCost);
            const slope = (d2 - d1) / (2 * eps);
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

// Draw the bifurcation diagram
function drawDiagram() {
    const R = parseInt(rateASlider.value) / 1000;
    const votingCost = parseInt(votingCostSlider.value) / 10;
    const losingCost = parseInt(losingCostSlider.value) / 10;

    // Update value displays
    rateAValue.textContent = (R * 100).toFixed(1) + '%';
    votingCostValue.textContent = votingCost.toFixed(1);
    losingCostValue.textContent = losingCost.toFixed(1);

    statusEl.textContent = 'Step 1: Finding bifurcation point...';

    // Use setTimeout to allow UI update
    setTimeout(() => {
        binomCache.clear();

        // Step 1: Find bifurcation point
        const bifPoint = findBifurcationPoint(R, votingCost, losingCost);
        const maxN = bifPoint + 5;

        const bifA = Math.max(1, Math.round(bifPoint * R));
        const bifB = Math.max(1, Math.round(bifPoint * (1 - R)));
        bifurcationPointEl.textContent = `N = ${bifPoint}`;
        bifurcationInfoEl.textContent = `A = ${bifA}, B = ${bifB}`;

        statusEl.textContent = 'Step 2: Calculating equilibria...';

        setTimeout(() => {
            // Step 2: Collect equilibrium data for all N up to bifurcation point
            const attractorPoints = [];
            const repellerPoints = [];

            for (let N = 3; N <= maxN; N++) {
                const nA = Math.max(1, Math.round(N * R));
                const nB = Math.max(1, Math.round(N * (1 - R)));

                if (nA < 1 || nB < 2) continue;

                const equilibria = findEquilibria(nA, nB, 1.0, votingCost, losingCost);

                for (const eq of equilibria) {
                    if (eq.isAttractor) {
                        attractorPoints.push({ N, p: eq.p, nA, nB });
                    } else {
                        repellerPoints.push({ N, p: eq.p, nA, nB });
                    }
                }
            }

            statusEl.textContent = 'Step 3: Drawing graph...';

            setTimeout(() => {
                // Step 3: Draw the graph
                drawGraph(R, votingCost, losingCost, maxN, bifPoint, attractorPoints, repellerPoints);

                statusEl.textContent = `Done. Attractor: ${attractorPoints.length} pts, Repeller: ${repellerPoints.length} pts, Bifurcation at N=${bifPoint}`;
            }, 10);
        }, 10);
    }, 10);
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

    // Horizontal grid lines (p_B axis: 0-100%)
    for (let p = 0; p <= 100; p += 20) {
        const y = margin.top + graphHeight * (1 - p / 100);
        ctx.beginPath();
        ctx.moveTo(margin.left, y);
        ctx.lineTo(canvas.width - margin.right, y);
        ctx.stroke();
    }

    // Vertical grid lines (N axis)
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

    // Y-axis title (rotated)
    ctx.save();
    ctx.translate(15, canvas.height / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'center';
    ctx.fillText('Equilibrium p*_B', 0, 0);
    ctx.restore();

    // Draw bifurcation point line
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

    // Helper function to draw equilibrium line
    function drawEquilibriumLine(points, color, isDotted) {
        if (points.length === 0) return;

        // Sort by N
        points.sort((a, b) => a.N - b.N);

        ctx.strokeStyle = color;
        ctx.lineWidth = 3;

        if (isDotted) {
            ctx.setLineDash([8, 6]);
        } else {
            ctx.setLineDash([]);
        }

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

        // Draw points
        ctx.fillStyle = color;
        for (const pt of points) {
            const x = margin.left + graphWidth * (pt.N / maxN);
            const y = margin.top + graphHeight * (1 - pt.p);
            ctx.beginPath();
            ctx.arc(x, y, 3, 0, Math.PI * 2);
            ctx.fill();
        }
    }

    // Draw attractor (red solid line)
    drawEquilibriumLine(attractorPoints, '#ff4444', false);

    // Draw repeller (blue dotted line)
    drawEquilibriumLine(repellerPoints, '#4488ff', true);

    // Title
    ctx.fillStyle = '#fff';
    ctx.font = 'bold 16px sans-serif';
    ctx.textAlign = 'center';
    ctx.fillText(
        `Bifurcation Diagram (R=${(R * 100).toFixed(1)}%, c=${votingCost.toFixed(1)}, L=${losingCost.toFixed(1)})`,
        canvas.width / 2,
        25
    );
}

// Event listeners with debounce
let debounceTimer;
function debouncedDraw() {
    clearTimeout(debounceTimer);
    debounceTimer = setTimeout(drawDiagram, 100);
}

rateASlider.addEventListener('input', debouncedDraw);
votingCostSlider.addEventListener('input', debouncedDraw);
losingCostSlider.addEventListener('input', debouncedDraw);

// Initial draw
drawDiagram();
