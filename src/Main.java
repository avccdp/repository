import java.io.IOException;
import java.util.ArrayList;

public class Main {
    public static void main(String[] args) throws IOException {

        Instance it = new Instance();
        String feilePath = "/inputdata";
        it.readData(feilePath);

        InitialSolution initSol = new InitialSolution(it);
        ArrayList<scheme> initScheme = initSol.getScheme();
        ArrayList<scheme> bestScheme = new ArrayList<scheme>();

        BranchPrice bp = new BranchPrice();
        bp.BBNode(it,initScheme,bestScheme,null,0);
    }
}
