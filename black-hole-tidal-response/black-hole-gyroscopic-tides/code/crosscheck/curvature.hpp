// Alternate Ricci evaluator. Differentiate the raised Christoffel symbols
// using g * partial(Gamma) = partial(first kind) - partial(g) * Gamma.
// Only second metric jets are consumed. Works for either chart.
template<class Metric>
void christoffelRicci(const Metric& g, S inv[4][4], S con[4][4][4], S out[4][4]){
    CO(i) for(int j=0;j<=i;j++){
        S r;
        CO(a){
            CO(b) if(a!=j){
                S lower=S(Q(1,2))*(g[b][j].h[i][a]-g[i][j].h[b][a]
                                      -g[b][a].h[i][j]+g[i][a].h[b][j]);
                CO(c){
                    lower-=g[b][c].d[a]*con[c][i][j];
                    lower.add(g[b][c].d[j],con[c][i][a]);
                }
                r.add(inv[a][b],lower);
            }
            CO(c){
                r.add(con[a][a][c],con[c][i][j]);
                r-=con[a][j][c]*con[c][i][a];
            }
        }
        out[i][j]=out[j][i]=r;
    }
}
// Trace reverse the connection symmetrically in both slots.
void symTrace(S (&C)[4][4], S con[4][4][4]){
    CO(i)CO(j){
        C[i][j]=con[0][i][j];
        CO(k){
            if(i==0)C[i][j]-=S(Q(1,2))*con[k][k][j];
            if(j==0)C[i][j]-=S(Q(1,2))*con[k][k][i];
        }
    }
}
