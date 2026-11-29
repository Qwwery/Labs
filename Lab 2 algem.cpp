#define _CRT_SECURE_NO_WARNINGS
#include <windows.h>
#include <iostream>
#include <fstream>
#include <vector>


using namespace std;

vector<vector<long long>> read(const string& filename)
{
    ifstream fin(filename);
    
    char c;
    while (c != '=')
        fin >> c;
    
    int n;
    fin >> n;
    vector<vector<long long>> A(n, vector<long long>(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            fin >> A[i][j];
    return A;
}

void print(vector<vector<long long>>& A, int n)
{
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
            cout << A[i][j] << " ";
        cout << '\n';
    }
}

void laplace(vector<vector<long long>>& A, int n, uint32_t maskR, uint32_t maskC)
{
    vector<int> CounterZeroRow(n), CounterZeroCol(n);
    for (int i = 0; i < n; ++i)
    {
        if (!(maskR & (1 << i)))
            for (int j = 0; j < n; ++j)
                if (A[i][j] == 0 && !(maskC & (1 << j)))
                {
                    CounterZeroCol[i]++;
                    CounterZeroRow[j]++;
                }
    }
    int maxCountZeroCol = 0, maxCountZeroRow = 0;
    for (int i = 0; i < n; ++i) {
        if (!(maskR & (1 << i)) && CounterZeroCol[i] > maxCountZeroCol)
            maxCountZeroCol = CounterZeroCol[i];
        if (!(maskC & (1 << i)) && CounterZeroRow[i] > maxCountZeroRow)
            maxCountZeroRow = CounterZeroRow[i];
    }

    bool maxZeroInRow = (CounterZeroCol[maxCountZeroCol] <= CounterZeroRow[maxCountZeroRow]);
    if (maxZeroInRow)
    {
        cout << "Разложение определителя по " << maxZeroInRow+1 << " строке\n";
        for (int k = 0; k < n; ++k)
        {
            if (!(maskR & (1 << k)) && A[maxZeroInRow][k] == 0)
                continue;
            cout << A[maxZeroInRow][k] << "\n";
            for (int i = 0; i < n; ++i)
                if (i != maxZeroInRow)
                {
                    for (int j = 0; j < n; ++j)
                        if (j != k)
                            cout << A[i][j] << " ";
                    cout << '\n';
                }   
        }
    }

    

}


int main(int argc, char* argv[]) {
    // ios_base::sync_with_stdio(0);
    // cin.tie(0);
    // cout.tie(0);
    
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
#ifdef _DEBUG
    freopen("res.txt", "r", stdout);
#endif

    string filename = argv[1];
    vector<vector<long long>> A = read(filename);
    int n = A.size();

    print(A, n);
    uint32_t maskR, maskC;   
    laplace(A, n, maskR, maskC);

}