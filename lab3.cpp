#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <lapacke.h>

using namespace std;

int n = 100;
int x_max = 10;
double del = 0.0;
double x = 0.0;
double ck = 0.0;
vector<double> hii(n);
vector<double> hi(n-1);
vector<double> z(n*n, 0.0);

//the function for computing exact eigenvectors
double Hermite_p(double x,int k){
    double a = 0.0;
    double b = 1.0;
    double c = 1.0;
    double h = 0.0;

    for(int i = 1; i<=k; i++){
        c=2*x*b - 2*(i-1)*a;
        a = b;
        b = c;
    }

    h = c*exp(-pow(x, 2)/2.0);

    return h;
}

int main(){

    //computing delta
    del = 2.0*x_max/(n-1);

    ofstream MyFile3("Exact_eigenvecs.txt");

    for(int i = 0; i<n; i++){
        //computing x value
        x=-x_max+del*i;

        //Computing diagonal and subdiagonal
        hii[i] = 1/pow(del, 2) + pow(x, 2)/2;
       
        if(i<n-1){
            hi[i] = -1/(2*pow(del, 2));
        }

        ck = 0.0;
        //computing the exact normalized eigenvectors & writing them into the file (step 3)
        for(int j = 0; j<n; j++){
            ck += pow(Hermite_p(x, j), 2) * del;
        }

        for(int j = 0; j<n; j++){
            MyFile3 << Hermite_p(x, j)/sqrt(ck) << " ";
        }
        MyFile3 << endl;
    }

    MyFile3.close();

    //diagonalizing the matrix and printing eigenvalues to the file
    int info = LAPACKE_dstev(LAPACK_ROW_MAJOR, 'V', n, &hii[0], &hi[0], &z[0], n);

    ofstream MyFile("Eigenvalues.txt");

    if (info == 0) {
        cout << "Diagonalization successful!" << endl;
       
        for (int i = 0; i<n; i++) {
              MyFile << hii[i] << endl;
        }
    }

    MyFile.close();


    //normalizing eigenvectors & and writing output to the file
    ck = 0.0;

    ofstream MyFile2("Normalized_eigenvectors.txt");

    for(int i = 0; i<n; i++){

        ck = 0.0;

        for(int j = 0; j<n; j++){
            ck += pow(z[i * n + j], 2) * del;
        }

    
        for(int j = 0; j<n; j++){
            z[i * n + j] /= sqrt(ck);

            MyFile2 << z[i * n + j] << " ";
        }
        MyFile2<<endl;
    }

    MyFile2.close();

    cout << "Eigenvalues and eigenvectors saved successfully!" << endl;

    //writing exact eigenvalues to the file
    ofstream MyFile4("Exact_eigenvalues.txt");

    for (int i = 0; i<n; i++) {
        MyFile4 << (i + 0.5) << endl;
    }

    MyFile4.close();

    return 0;
}