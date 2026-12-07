import java.util.*;

public final class StopRecombination {
    private static final double EPS = 1e-8;
    private final Instance it;
    private final route original;
    private final int L;
    private final int[] nodes;
    private final double[] base;
    private final double returnBase;
    private final double routeQ;
    private final double routeOnlyCost;
    private final boolean[][] eligible;
    private final int[][] candidates;
    private final int[][] candidateIndex;
    private final double[][] moveConstant;
    private final double[][] baseMoveTime;
    private final double[][] minSuffixMove;
    private final double[] suffixRouteBase;
    private final double[] suffixRouteDecay;
    private final BitSet assigned;
    private final int[] assignment;
    private int[] bestAssignment;
    private double bestCost;
    private long expanded, prunedLB, prunedDominance, prunedPartialDominance, terminalShortcuts;
    private long suffixBoundCacheHits, suffixBoundCacheMisses;
    private final HashMap<BitSet, ArrayList<Pareto>>[] memo;
    private long memoEntries;
    private final HashMap<BitSet, ArrayList<PartialPareto>>[][] partialMemo;
    private final HashMap<Double, double[]>[] suffixBoundCache;
    private int suffixCacheEntries;

    private static class Pareto {
        final double wait, cost;
        Pareto(double w, double c) {wait = w; cost = c;}
    }

    private static class PartialPareto {
        final double arrival, wait, cost;
        PartialPareto(double a, double w, double c) {arrival=a;wait=w;cost=c;}
    }

    @SuppressWarnings("unchecked")
    public StopRecombination(Instance it, route r) {
        this.it = it;
        this.original = r;
        this.L = r.path.size() - 2;
        if (L < 1 || r.path.get(0) != 0 || r.path.get(L + 1) != it.numN - 1)
            throw new IllegalArgumentException("Expected vehicle path [0,...,terminal] with at least one stop: " + r.path);
        this.nodes = new int[L + 1];
        this.base = new double[L + 1];
        this.eligible = new boolean[L + 1][it.numN];
        this.candidates = new int[L + 1][];
        this.candidateIndex = new int[L + 1][it.numN];
        for (int j=0; j<=L; j++) Arrays.fill(candidateIndex[j],-1);
        this.moveConstant = new double[L + 1][it.numN];
        this.baseMoveTime = new double[L + 1][it.numN];
        this.minSuffixMove = new double[L + 2][it.numN];
        this.suffixRouteBase = new double[L + 2];
        this.suffixRouteDecay = new double[L + 2];
        this.assigned = new BitSet(it.numN);
        this.assignment = new int[it.numN];
        Arrays.fill(assignment, -1);
        this.memo = (HashMap<BitSet, ArrayList<Pareto>>[]) new HashMap[L + 2];
        this.partialMemo = (HashMap<BitSet, ArrayList<PartialPareto>>[][]) new HashMap[L + 2][];
        this.suffixBoundCache = (HashMap<Double, double[]>[]) new HashMap[L + 2];
        final boolean[] onPath = new boolean[it.numN];
        onPath[0] = true;
        onPath[it.numN - 1] = true;
        double q = 0, sum = it.ps;
        for (int j = 1; j <= L; ++j) {
            int m = r.path.get(j);
            nodes[j] = m;
            onPath[m] = true;
            base[j] = base[j - 1] + it.T[r.path.get(j - 1)][m];
            q += it.q[m];
            sum += it.P_r[m] + it.d[m] * base[j];
        }
        this.routeQ = q;
        this.routeOnlyCost = sum;
        this.returnBase = base[L] + it.T[nodes[L]][it.numN - 1];
        for (int j = 1; j <= L; ++j) {
            int m = nodes[j];
            ArrayList<Integer> opts = new ArrayList<>();
            for (int c : it.C) {
                if (onPath[c] || it.feaMove[m][c] != 1 ||
                    it.Tmb[c][m] >= it.M - 1e-6 || routeQ + it.q[c] > it.W + EPS) continue;
                double tm = it.Tmb[c][m];
                if (tm > it.Tmax + EPS) continue;

                if (it.stopUseReturnFeasibilityFilter &&
                    returnBase + Math.max(0.0,tm-base[j]) > it.Tmax + EPS) continue;
                double a = it.P_m[c] - it.P[c] * it.md[c][m];
                double lowerCost = a + it.d[c] * Math.max(base[j], tm);

                if (it.stopUseNonNegativeFilter && lowerCost >= -EPS) continue;
                eligible[j][c] = true;
                moveConstant[j][c] = a;
                baseMoveTime[j][c] = tm;
                opts.add(c);
            }
            final int jj = j;
            opts.sort((x,y) -> Double.compare(
                moveConstant[jj][x] + it.d[x] * Math.max(base[jj], baseMoveTime[jj][x]),
                moveConstant[jj][y] + it.d[y] * Math.max(base[jj], baseMoveTime[jj][y])));
            candidates[j] = opts.stream().mapToInt(Integer::intValue).toArray();
            for (int k=0;k<candidates[j].length;k++) candidateIndex[j][candidates[j][k]]=k;
        }
        for (int j = L; j >= 1; --j) {
            int m = nodes[j];
            suffixRouteBase[j] = suffixRouteBase[j+1] + it.P_r[m] + it.d[m] * base[j];
            suffixRouteDecay[j] = suffixRouteDecay[j+1] + it.d[m];
            for (int c : it.C) {
                double lb = eligible[j][c]
                    ? moveConstant[j][c] + it.d[c] * Math.max(base[j], baseMoveTime[j][c])
                    : 0.0;
                minSuffixMove[j][c] = Math.min(minSuffixMove[j+1][c], Math.min(0, lb));
            }
        }
        bestCost = routeOnlyCost;
        bestAssignment = assignment.clone();
    }

    public double getRouteOnlyCost() { return routeOnlyCost; }
    public double getBestCost() { return bestCost; }
    public long getStatesExpanded() { return expanded; }
    public long getLowerBoundPrunes() { return prunedLB; }
    public long getDominancePrunes() { return prunedDominance; }
    public long getIntraStopPrunes() { return prunedPartialDominance; }
    public long getTerminalShortcuts() { return terminalShortcuts; }
    public long getSuffixBoundCacheHits() { return suffixBoundCacheHits; }
    public long getSuffixBoundCacheMisses() { return suffixBoundCacheMisses; }

    public double initialLowerBound() {
        double lb = it.ps + suffixRouteBase[1];
        for (int c : it.C) lb += minSuffixMove[1][c];
        return lb;
    }

    public scheme solveExact() {
        if (returnBase > it.Tmax + EPS || routeQ > it.W + EPS) return null;

        if (it.stopUseHeuristicWarmStart) runHeuristicPasses();
        if (!it.stopUseLowerBound || initialLowerBound() < bestCost - EPS) {
            dfsStop(1, 0.0, routeQ, it.ps);
        }
        scheme result = materialize(bestAssignment);
        if (it.stopVerifyCosts && result != null && Math.abs(result.inspectS - bestCost) > 1e-6)
            throw new IllegalStateException("Recombination cost mismatch: " + result.inspectS + " vs " + bestCost);
        return result;
    }

    public scheme solveHeuristic() {
        if (returnBase > it.Tmax + EPS || routeQ > it.W + EPS) return null;
        runHeuristicPasses();
        return materialize(bestAssignment);
    }

    private void runHeuristicPasses() {
        int attempts = Math.max(1, it.stopHeuristicPasses);
        for (int pass = 0; pass < attempts; pass++) {
            Arrays.fill(assignment, -1);
            assigned.clear();
            double q = routeQ;
            double delay = 0;
            double cost = it.ps;
            boolean feasible = true;
            for (int j = 1; j <= L; j++) {
                double at = base[j] + delay;
                cost += it.P_r[nodes[j]] + it.d[nodes[j]] * at;

                ArrayList<Double> thresholds = new ArrayList<>();
                thresholds.add(delay);
                for (int c : candidates[j]) if (!assigned.get(c))
                    thresholds.add(Math.max(delay, baseMoveTime[j][c] - base[j]));
                Collections.sort(thresholds);
                double minScore = 0.0, chosenDelay = delay;
                int[] chosen = new int[0];
                double chosenQ = 0, chosenCost = 0;
                double previous = Double.NaN;
                for (double threshold : thresholds) {
                    if (Math.abs(threshold - previous) < EPS) continue;
                    previous = threshold;
                    ArrayList<Integer> available = new ArrayList<>();
                    for (int c : candidates[j]) {
                        if (assigned.get(c) || baseMoveTime[j][c] > base[j] + threshold + EPS) continue;
                        if (moveCost(j,c,at) < -EPS) available.add(c);
                    }
                    final int jj = j;
                    final double arrival = at;
                    if (pass % 3 == 0) available.sort((a,b) -> Double.compare(
                        moveCost(jj,a,arrival)/Math.max(it.q[a],EPS),
                        moveCost(jj,b,arrival)/Math.max(it.q[b],EPS)));
                    else if (pass % 3 == 1) available.sort((a,b) -> Double.compare(moveCost(jj,a,arrival),moveCost(jj,b,arrival)));
                    else available.sort((a,b) -> Double.compare(it.q[a],it.q[b]));
                    ArrayList<Integer> picked = new ArrayList<>();
                    double qSum = 0, moveSum = 0, actualDelay = delay;
                    for (int c : available) {
                        if (q + qSum + it.q[c] > it.W + EPS) continue;
                        picked.add(c);
                        qSum += it.q[c];
                        moveSum += moveCost(j,c,at);
                        actualDelay = Math.max(actualDelay,baseMoveTime[j][c]-base[j]);
                    }
                    double anticipation = (pass % 4 == 3) ? 0 : (pass % 4 == 2 ? 0.5 : 1.0);
                    double score = moveSum + anticipation * suffixRouteDecay[j+1] * (actualDelay - delay);
                    if (score < minScore - EPS) {
                        minScore = score;
                        chosenDelay = actualDelay;
                        chosen = picked.stream().mapToInt(Integer::intValue).toArray();
                        chosenQ = qSum;
                        chosenCost = moveSum;
                    }
                }
                for (int c : chosen) { assignment[c] = j; assigned.set(c); }
                q += chosenQ;
                cost += chosenCost;
                delay = chosenDelay;
                if (returnBase + delay > it.Tmax + EPS) { feasible = false; break; }
            }
            if (feasible && cost < bestCost - EPS) rememberBest(cost);
        }
        Arrays.fill(assignment, -1);
        assigned.clear();
    }

    private double moveCost(int j, int c, double arrival) {
        return moveConstant[j][c] + it.d[c] * Math.max(arrival,baseMoveTime[j][c]);
    }

    private void dfsStop(int j, double delay, double q, double cost) {
        expanded++;
        if (returnBase + delay > it.Tmax + EPS) return;
        if (j > L) {
            if (cost < bestCost - EPS) rememberBest(cost);
            return;
        }
        if (it.stopUseDominance && isDominated(j,delay,cost)) {prunedDominance++; return;}
        if (it.stopUseLowerBound && lowerBound(j,0,base[j]+delay,delay,q,cost,true) >= bestCost - EPS) {
            prunedLB++; return;
        }
        double at = base[j] + delay;
        if (at > it.Tmax + EPS) return;
        double updated = cost + it.P_r[nodes[j]] + it.d[nodes[j]] * at;
        if (it.stopUseTerminalStopShortcut && j==L && terminalStopShortcut(j,at,delay,q,updated)) return;
        dfsStopAssignments(j,0,at,delay,q,updated);
    }

    private boolean terminalStopShortcut(int j,double arrival,double delay,double q,double cost) {
        double addQ=0.0, addC=0.0, delayMax=delay;
        int[] chosen=new int[candidates[j].length];
        int count=0;
        for (int c:candidates[j]) {
            if (assigned.get(c)) continue;
            double v=moveCost(j,c,arrival);
            if (v>=-EPS) continue;
            chosen[count++]=c;
            addQ+=it.q[c];
            addC+=v;
            delayMax=Math.max(delayMax,baseMoveTime[j][c]-base[j]);
        }
        if (q+addQ>it.W+EPS || returnBase+delayMax>it.Tmax+EPS) return false;
        terminalShortcuts++;
        for(int i=0;i<count;i++) {
            int c=chosen[i];assigned.set(c);assignment[c]=j;
        }
        if (cost+addC<bestCost-EPS) rememberBest(cost+addC);
        for(int i=0;i<count;i++) {
            int c=chosen[i];assigned.clear(c);assignment[c]=-1;
        }
        return true;
    }

    private void dfsStopAssignments(int j,int k,double arrival,double delay,double q,double cost) {
        if (returnBase + delay > it.Tmax + EPS) return;
        int[] opts = candidates[j];
        if (k == opts.length) { dfsStop(j+1,delay,q,cost); return; }
        if (it.stopUseIntraStopDominance && k>0 && isPartiallyDominated(j,k,arrival,delay,cost)) {
            prunedPartialDominance++; return;
        }
        if (it.stopUseLowerBound && it.stopUsePartialBound &&
            lowerBound(j,k,arrival,delay,q,cost,false) >= bestCost - EPS) {
            prunedLB++; return;
        }
        int c = opts[k];
        if (assigned.get(c)) {dfsStopAssignments(j,k+1,arrival,delay,q,cost); return;}
        double newDelay = Math.max(delay,baseMoveTime[j][c]-base[j]);
        double contribution = moveCost(j,c,arrival);
        boolean canInclude = q + it.q[c] <= it.W + EPS &&
            returnBase + newDelay <= it.Tmax + EPS &&
            (!it.stopUseNonNegativeFilter || contribution < -EPS);

        boolean includeFirst = !it.stopUseAdaptiveBranchOrder ||
            contribution + (newDelay-delay) * suffixRouteDecay[j+1] < 0;
        if (canInclude && includeFirst) {
            includeCandidate(j,k,arrival,newDelay,q,cost,c,contribution);
        }
        dfsStopAssignments(j,k+1,arrival,delay,q,cost);
        if (canInclude && !includeFirst) {
            includeCandidate(j,k,arrival,newDelay,q,cost,c,contribution);
        }
    }

    private void includeCandidate(int j,int k,double arrival,double newDelay,
                                  double q,double cost,int c,double contribution) {
        assigned.set(c);
        assignment[c] = j;
        dfsStopAssignments(j,k+1,arrival,newDelay,q+it.q[c],cost+contribution);
        assignment[c] = -1;
        assigned.clear(c);
    }

    private double lowerBound(int j,int k,double arrival,double delay,double q,
                              double cost,boolean includeCurrentRoute) {
        int firstRoute = includeCurrentRoute ? j : j+1;
        double routeLB = cost + suffixRouteBase[firstRoute] + delay * suffixRouteDecay[firstRoute];
        double free = Math.max(0, it.W - q);
        double cheap = routeLB;
        ArrayList<double[]> profits = it.stopUseCapacityBound ? new ArrayList<>() : null;
        for (int c:it.C) {
            if (assigned.get(c)) continue;
            double v = remainingMobileLB(j,k,c,arrival,delay);
            cheap += v;
            if (profits != null && v < -EPS) profits.add(new double[]{-v,it.q[c]});
        }

        if (profits == null || cheap >= bestCost - EPS) return cheap;
        profits.sort((a,b)->Double.compare(b[0]/Math.max(b[1],EPS),a[0]/Math.max(a[1],EPS)));
        double lb=routeLB;
        for (double[] p:profits) {
            if (p[1] <= EPS) {lb-=p[0];continue;}
            double frac=Math.min(1.0,free/p[1]);
            lb-=p[0]*frac;
            free-=frac*p[1];
            if(free<=EPS) break;
        }
        return lb;
    }

    private double remainingMobileLB(int j,int k,int c,double arrival,double departDelay) {
        double v=mobileLB(j+1,c,departDelay);
        if (eligible[j][c] && (!it.stopUseDecisionAwareBound || candidateIndex[j][c]>=k)) {
            double current=moveCost(j,c,arrival);
            if (current<v) v=current;
        }
        return Math.min(0.0,v);
    }

    private double mobileLB(int j,int c,double delay) {
        if (j>L) return 0.0;
        if (!it.stopUseDelayAwareBound) return minSuffixMove[j][c];
        if (!it.stopUseSuffixBoundCache) return computeFutureMobileLB(j,c,delay);
        HashMap<Double,double[]> cache=suffixBoundCache[j];
        if (cache==null) {cache=new HashMap<>(); suffixBoundCache[j]=cache;}
        double[] values=cache.get(delay);
        if(values!=null) {suffixBoundCacheHits++;return values[c];}
        suffixBoundCacheMisses++;
        if (suffixCacheEntries>=it.stopMaxSuffixCacheEntries)
            return computeFutureMobileLB(j,c,delay);
        values=new double[it.numN];
        for(int cc:it.C) values[cc]=computeFutureMobileLB(j,cc,delay);
        cache.put(delay,values);
        suffixCacheEntries++;
        return values[c];
    }

    private double computeFutureMobileLB(int start,int c,double delay) {
        double best=0.0;
        for(int j=start;j<=L;j++) {
            if(!eligible[j][c]) continue;
            double v=moveConstant[j][c]+it.d[c]*Math.max(base[j]+delay,baseMoveTime[j][c]);
            if(v<best) best=v;
        }
        return best;
    }

    @SuppressWarnings("unchecked")
    private boolean isPartiallyDominated(int j,int k,double arrival,double delay,double cost) {
        if(partialMemo[j]==null)
            partialMemo[j]=(HashMap<BitSet,ArrayList<PartialPareto>>[])new HashMap[candidates[j].length+1];
        HashMap<BitSet,ArrayList<PartialPareto>> states=partialMemo[j][k];
        if(states==null) {states=new HashMap<>();partialMemo[j][k]=states;}
        ArrayList<PartialPareto> front=states.get(assigned);
        if(front==null) {
            if(memoEntries>=it.stopMaxMemoEntries) return false;
            front=new ArrayList<>(2);
            front.add(new PartialPareto(arrival,delay,cost));
            states.put((BitSet)assigned.clone(),front);
            memoEntries++;
            return false;
        }
        for(PartialPareto p:front) {
            if(p.arrival<=arrival+EPS && p.wait<=delay+EPS && p.cost<=cost+EPS)
                return true;
        }
        for(int i=front.size()-1;i>=0;i--) {
            PartialPareto p=front.get(i);
            if(arrival<=p.arrival+EPS && delay<=p.wait+EPS && cost<=p.cost+EPS)
                front.remove(i);
        }
        if(memoEntries<it.stopMaxMemoEntries) {
            front.add(new PartialPareto(arrival,delay,cost));
            memoEntries++;
        }
        return false;
    }

    private boolean isDominated(int j,double delay,double cost) {
        HashMap<BitSet,ArrayList<Pareto>> states = memo[j];
        if (states == null) { states = new HashMap<>(); memo[j] = states; }
        ArrayList<Pareto> front = states.get(assigned);
        if (front == null) {
            if (memoEntries >= it.stopMaxMemoEntries) return false;
            front = new ArrayList<>(2);
            front.add(new Pareto(delay,cost));
            states.put((BitSet)assigned.clone(),front);
            memoEntries++;
            return false;
        }
        for (Pareto p : front) {
            if (p.wait <= delay + EPS && p.cost <= cost + EPS) return true;
        }
        for (int i = front.size()-1; i>=0; --i) {
            Pareto p=front.get(i);
            if (delay <= p.wait + EPS && cost <= p.cost + EPS) front.remove(i);
        }
        if (memoEntries < it.stopMaxMemoEntries) {
            front.add(new Pareto(delay,cost));
            memoEntries++;
        }
        return false;
    }

    private void rememberBest(double cost) {
        bestCost = cost;
        bestAssignment = assignment.clone();
    }

    public scheme materialize(int[] assign) {
        if (assign == null) return null;
        route newRoute = new route();
        double[] arrivals = new double[L+1];
        double delay = 0, q = routeQ;
        newRoute.path.add(0);
        newRoute.pathAT.add(0.0);
        newRoute.pathLT.add(0.0);
        scheme result = new scheme();
        for (int j=1; j<=L; j++) {
            int m = nodes[j];
            double at = base[j]+delay;
            double leave = at;
            move group = null;
            for (int c : it.C) if (assign[c] == j) {
                if (!eligible[j][c]) throw new IllegalArgumentException("Ineligible movement "+c+" -> "+m);
                if (group == null) { group = new move(); group.addcity(m,it); }
                group.addcity(c,it);
                group.groupAT.set(group.groupAT.size()-1,Math.max(at,baseMoveTime[j][c]));
                leave = Math.max(leave,baseMoveTime[j][c]);
                q += it.q[c];
            }
            if (group != null) result.setM(group);
            newRoute.path.add(m);
            newRoute.pathAT.add(at);
            newRoute.pathLT.add(leave);
            arrivals[j] = at;
            delay = leave-base[j];
        }
        newRoute.path.add(it.numN-1);
        newRoute.pathAT.add(returnBase+delay);
        newRoute.pathLT.add(returnBase+delay);
        newRoute.setRQ(routeQ);
        result.setR(newRoute);
        result.setQ(q);
        result.inspectS = newRoute.getInspectR(it);
        for (move m : result.mList) result.inspectS += m.getInspectM(it);
        result.getProfit(it);
        return result;
    }
}
