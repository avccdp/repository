import java.util.ArrayList;
import java.util.Collections;

public class InitialSolution {
    ArrayList<scheme> initScheme;

    public InitialSolution(Instance it){
        this.initScheme = new ArrayList<scheme>();
        ArrayList<Integer> unUseV = new ArrayList<>();
        for (int i = 1; i < it.numN-1; i++) {
            unUseV.add(i);
        }

        int terminal = it.numN - 1;
        while (this.initScheme.size() < it.K && !unUseV.isEmpty()) {

            scheme initS = new scheme();
            route initR = new route();
            int lastV = 0;
            double lastQ = 0.0;
            double lastT = 0.0;
            initR.addcity(0,it);
            ArrayList<Integer> KunUseV = new ArrayList<>();
            for (Integer i : unUseV) {
                KunUseV.add(i);
            }

            while (!KunUseV.isEmpty()) {
                ArrayList<Double> wCoef = new ArrayList<>();

                for (Integer v : KunUseV) {
                    wCoef.add(it.P[v] / (it.T[lastV][v] + it.T[v][it.numN-1] - it.T[lastV][it.numN-1]));
                }

                double maxW = Collections.max(wCoef);
                int maxVid = wCoef.indexOf(maxW);
                int maxV = KunUseV.get(maxVid);

                double travel = it.T[lastV][maxV];
                double arrival = lastT + travel;
                double returnTravel = it.T[maxV][terminal];
                if (travel < it.M && returnTravel < it.M && arrival + returnTravel <= it.Tmax
                        && lastQ + it.q[maxV] <= it.W && it.P[maxV] - it.d[maxV] * arrival > 0) {
                    addStop(initR, maxV, arrival);
                    lastT = arrival;
                    lastV = maxV;
                    lastQ += it.q[maxV];
                    unUseV.remove((Integer) maxV);
                }
                KunUseV.remove(maxVid);
            }
            if (lastV == 0) {
                break;
            }
            addStop(initR, terminal, lastT + it.T[lastV][terminal]);
            initR.setRQ(lastQ);
            initS.setR(initR);
            initS.setQ(lastQ);
            this.initScheme.add(initS);
            initS.r.getProfit(it);
        }

        ArrayList<Integer> movableV = new ArrayList<>();
        for (Integer v : unUseV) {
            ArrayList<Double> allMdW = new ArrayList<>();
            ArrayList<Double> mdW = new ArrayList<>();
            for (int i = 1; i < it.numN-1; i++) {
                allMdW.add(it.md[v][i]);
                mdW.add(it.md[v][i]);
            }
            while (!mdW.isEmpty()) {
                double maxMd = Collections.max(mdW);
                int maxM = allMdW.indexOf(maxMd) + 1;
                for (scheme s : this.initScheme) {
                    int maxMid = s.r.path.indexOf(maxM);

                    if (maxMid > 0 && it.T[v][maxM] <= s.r.pathAT.get(maxMid) && (s.Q + it.q[v]<=it.W) && (it.P[v]*maxMd - it.d[v]*s.r.pathAT.get(maxMid) > 0)) {
                        boolean flag = true;
                        for (move m : s.mList) {

                            if (m.group.get(0) == maxM) {
                                m.addcity(v,it);
                                s.updateCust();
                                s.setQ(s.Q + it.q[v]);
                                m.updateAT(s.r,it,s);
                                movableV.add(v);
                                flag = false;
                            }
                        }
                        if (flag) {
                            move newM = new move();
                            newM.addcity(maxM,it);
                            newM.addcity(v,it);
                            s.setM(newM);
                            s.setQ(s.Q + it.q[v]);
                            newM.updateAT(s.r,it,s);
                            movableV.add(v);
                        }
                        mdW.clear();
                    }
                }
                mdW.remove((Double) maxMd);
            }
        }
        unUseV.removeAll(movableV);

        for (int customer : it.C1) {
            if (unUseV.contains(customer) && !appendMandatoryCustomer(customer, it)) {
                assignDedicatedRoute(customer, it);
            }
        }
    }

    private boolean appendMandatoryCustomer(int customer, Instance it) {
        int terminal = it.numN - 1;
        double returnTravel = it.T[customer][terminal];
        scheme best = null;
        double bestArrival = Double.POSITIVE_INFINITY;

        for (scheme candidate : this.initScheme) {
            route path = candidate.r;
            int lastIndex = path.path.size() - 2;
            int lastStop = path.path.get(lastIndex);
            double travel = it.T[lastStop][customer];
            double arrival = path.pathLT.get(lastIndex) + travel;
            if (candidate.Q + it.q[customer] <= it.W
                    && travel < it.M && returnTravel < it.M
                    && arrival + returnTravel <= it.Tmax && arrival < bestArrival) {
                best = candidate;
                bestArrival = arrival;
            }
        }
        if (best == null) {
            return false;
        }

        route path = best.r;
        int terminalIndex = path.path.size() - 1;
        path.path.add(terminalIndex, customer);
        path.pathAT.add(terminalIndex, bestArrival);
        path.pathLT.add(terminalIndex, bestArrival);
        double returnTime = bestArrival + returnTravel;
        path.pathAT.set(terminalIndex + 1, returnTime);
        path.pathLT.set(terminalIndex + 1, returnTime);
        path.setRQ(path.rQ + it.q[customer]);
        best.setQ(best.Q + it.q[customer]);
        best.customers.add(customer);
        best.getProfit(it);
        return true;
    }

    private void assignDedicatedRoute(int customer, Instance it) {
        int terminal = it.numN - 1;
        double arrival = it.T[0][customer];
        double returnTravel = it.T[customer][terminal];
        if (it.q[customer] > it.W || arrival >= it.M || returnTravel >= it.M
                || arrival + returnTravel > it.Tmax) {
            return;
        }

        int replacement = -1;
        if (this.initScheme.size() >= it.K) {
            double lowestProfit = Double.POSITIVE_INFINITY;
            for (int index = 0; index < this.initScheme.size(); index++) {
                scheme candidate = this.initScheme.get(index);
                boolean servesMandatoryCustomer = false;
                for (int mandatory : it.C1) {
                    if (candidate.customers.contains(mandatory)) {
                        servesMandatoryCustomer = true;
                        break;
                    }
                }
                if (!servesMandatoryCustomer) {
                    double profit = candidate.getProfit(it);
                    if (profit < lowestProfit) {
                        lowestProfit = profit;
                        replacement = index;
                    }
                }
            }
            if (replacement < 0) {
                return;
            }
        }

        route path = new route();
        addStop(path, 0, 0.0);
        addStop(path, customer, arrival);
        addStop(path, terminal, arrival + returnTravel);
        path.setRQ(it.q[customer]);
        scheme dedicated = new scheme();
        dedicated.setR(path);
        dedicated.setQ(it.q[customer]);
        dedicated.getProfit(it);

        if (replacement >= 0) {
            this.initScheme.set(replacement, dedicated);
        } else {
            this.initScheme.add(dedicated);
        }
    }

    private void addStop(route path, int node, double arrival) {
        path.path.add(node);
        path.pathAT.add(arrival);
        path.pathLT.add(arrival);
    }

    public ArrayList<scheme> getScheme() {
        return this.initScheme;
    }
}
