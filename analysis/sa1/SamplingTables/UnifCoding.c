#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include <string.h>

// Min of 2 ints
static int Min2(int x1, int x2);
// Max of 2 ints
static int Max2(int x1, int x2);
// Partial sum from i to m
static int Sum1(int row[], int m, int i);
// Random integer between low and high
static int RandomInteger(int low, int high);
// Mean of double vector
double MeanDouble(double vector[], int n);
// SD of double vector
double SDDouble(double vector[], int n);
// CV2 of double vector
double CV2Double(double vector[], int n);
// Sum of int vector
int Sum(int vector[], int n);


int main(int argc, const char * argv[])
{

    clock_t start = clock();
    srand((unsigned)time(NULL));
    rand();

    // Enter row and column margins here
    int row_s[2] = {120,80};
    int col_s[2] = {105, 95};
    //int row_s[5] = {10,11,13,39,62};
    //int col_s[3] = {65,45,25};

    // Enter number of iterations here
    int B = 1000;

    // This program returns estimate of # tables and SE of # tables and Cv2 of # tables
    int m = sizeof(row_s)/sizeof(row_s[0]);
    int n = sizeof(col_s)/sizeof(col_s[0]);

    int row[m];
    int col[n];

    int l;
    int u;

    double *w;
    w = (double*)calloc(B,sizeof(double));

    int results[m][n];


    for (int b = 0; b < B; b++){

        double wv = 1;

        for (int i = 0; i < m; i++){row[i] = row_s[i];}
        for (int j = 0; j < n; j++){col[j] = col_s[j];}

        for(int j = 0; j < n; j++){
            for (int i = 0; i < m; i++){
                l = Max2(0, col[j]-Sum1(row,m,i));
                u = Min2(col[j],row[i]);
                if(l > u){printf("Error!\n");}
                results[i][j] = RandomInteger(l,u);
                row[i] = row[i]-results[i][j];
                col[j] = col[j]-results[i][j];

                wv = wv * (u-l+1);
            }
        }

        w[b] = wv;
        for(int i = 0; i < m; i++){if(row[i]!=0){printf("ERROR: BAD TABLE ROW: %d\n",i);return(0);}}
        for(int j = 0; j < n; j++){if(col[j]!=0){printf("ERROR: BAD TABLE COL: %d\n", j);return(0);}}

    }

    double estimate = MeanDouble(w,B);
    double se = (double) (SDDouble(w,B)/pow(B,.5));
    double cv2 = (double) pow(se*pow(B,.5),2)/pow(estimate,2);

    printf("Estimate is: %e\n", estimate);
    printf("Standard error is %e\n", se);
    printf("CV2 is %f\n", cv2);

    clock_t end = clock();
    double time = (end - start)/(double)CLOCKS_PER_SEC;
    printf("%f seconds,", time);

}

static int Min2(int x1, int x2)
{
    if(x1 <= x2){
        return(x1);
    } else {
        return(x2);
    }
}

static int Max2(int x1, int x2)
{
    if(x1 >= x2){
        return(x1);
    } else {
        return(x2);
    }
}

static int Sum1(int row[], int m, int i)
{
    int S = 0;

    for(int a = i+1; a < m; a++){S = S + row[a];}

    return(S);
}

static int RandomInteger(int low, int high)
{
    if (low < high){
        int k, k2;
        double d, d2;
        d = (double) rand()/((double) RAND_MAX+1);
        k = (int) (d*(high-low+1));
        d2 = (double) rand()/((double) RAND_MAX+1);
        k2 = (int) (d2*(high-low+1));
        return(low+k2);} else if(low==high){return(low);
        }else {printf("Error: Random Integer: l=%d, u=%d\n", low,high);return(0);}
}

double MeanDouble(double vector[], int n)
{
    double S = 0;
    for(int i = 0; i < n; i++){
        S = S+vector[i];
    }
    return((double) S/n);
}

double SDDouble(double vector[], int n)
{
    double S = 0;
    double mean = MeanDouble(vector,n);
    for (int i = 0; i < n; i++){
        S = S+pow(vector[i]-mean,2);
    }

    return(sqrt(S/n));
}

double CV2Double(double vector[], int n)
{
    double S = (double) pow(SDDouble(vector, n), 2) / pow(MeanDouble(vector,n),2);
    return S;
}

int Sum(int vector[], int n)
{
    int S = 0;
    for(int i = 0;i < n;i++){
        S = S+vector[i];
    }
    return(S);
}





