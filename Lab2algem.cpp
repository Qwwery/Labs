#define _CRT_SECURE_NO_WARNINGS
#include <locale.h>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cstdint>
#include <vector>

inline __int128_t abs128(__int128_t x) { 
    return x < 0 ? -x : x; 
}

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

void print(const vector<vector<long long>>& A, int n, uint32_t maskR = 0, uint32_t maskC = 0)
{
    for (int i = 0; i < n; ++i)
    {
        if (maskR & (1u << i)) continue;
        for (int j = 0; j < n; ++j)
            if (!(maskC & (1u << j)))
                cout << A[i][j] << " ";
        cout << '\n';
    }
}

struct Fenwick {
    vector<int> t;
    int n;
    Fenwick(int n) : t(n + 1, 0), n(n) {}
    void add(int i, int v) { for (++i; i <= n; i += i & -i) t[i] += v; }
    int sum(int i) { int s = 0; for (++i; i > 0; i -= i & -i) s += t[i]; return s; }
    int query(int l, int r) { return l > r ? 0 : sum(r) - (l ? sum(l - 1) : 0); }
};

// fix
long long laplace(const vector<vector<long long>>& A, int N,
                    int n, uint32_t maskR, uint32_t maskC)
{ 
    if (n == 1)
        for (int i = 0; i < N; ++i)
            if (!(maskR & (1u << i)))
                for (int j = 0; j < N; ++j)
                    if (!(maskC & (1u << j)))
                        return A[i][j];
    vector<int> CounterZeroRow(N), CounterZeroCol(N);
    for (int i = 0; i < N; ++i)
    {
        if (!(maskR & (1u << i)))
            for (int j = 0; j < N; ++j)
                if (A[i][j] == 0 && !(maskC & (1u << j)))
                {
                    CounterZeroRow[i]++;
                    CounterZeroCol[j]++;
                }
    }
    int maxCountZeroCol = -1, maxCountZeroRow = -1;
    for (int i = 0; i < N; ++i) {
        if (!(maskR & (1u << i)) && (maxCountZeroRow == -1 || CounterZeroRow[i] > CounterZeroRow[maxCountZeroRow]))
                maxCountZeroRow = i;
        if (!(maskC & (1u << i)) && (maxCountZeroCol == -1 || CounterZeroCol[i] > CounterZeroCol[maxCountZeroCol]))
                maxCountZeroCol = i;
    }

    bool expand_by_row = (CounterZeroRow[maxCountZeroRow] >= CounterZeroCol[maxCountZeroCol]);
    int fixed_idx = expand_by_row ? maxCountZeroRow : maxCountZeroCol;
    
    if (N == n) cout << "Разложение определителя по " << fixed_idx + 1 << (expand_by_row ? " строке\n" : " столбцу\n");

    long long det = 0;
    vector<long long> steps;
    if (N == n) steps.reserve(n);

    int v_fixed = 0;
    if (expand_by_row) {
        for (int i = 0; i < fixed_idx; ++i)
            if (!(maskR & (1u << i))) v_fixed++;
    }
    else 
        for (int j = 0; j < fixed_idx; ++j)
            if (!(maskC & (1u << j))) v_fixed++;

    int v_moving = 0;

    for (int k = 0; k < N; ++k) 
    {
        int r = expand_by_row ? fixed_idx : k;
        int c = expand_by_row ? k : fixed_idx;
        uint32_t iter_mask = expand_by_row ? maskC : maskR;

        if (iter_mask & (1u << k)) continue;
        int sign = ((v_fixed + v_moving) % 2 == 0) ? 1 : -1; 
        ++v_moving;
        if (A[r][c] == 0) continue;

        
        
        long long minor_det = laplace(A, N, n - 1, maskR | (1u << r), maskC | (1u << c));
        long long term = sign * A[r][c] * minor_det;

        det += term;
        if (N == n) steps.push_back(term);

        if (N == n) { cout << (sign * A[r][c]) << "\n"; print(A, N, maskR | (1u << r), maskC | (1u << c)); cout << "= " << sign * A[r][c] << "*" << (minor_det >= 0 ? "" : "(") << minor_det << (minor_det >= 0 ? "" : ")") << " = " << term << "\n"; }
    }
    
    if (N == n) {
        cout << "Определитель матрицы по рекурсивной формуле: ";
        if (steps.empty())
            cout << 0;
        else 
            for (int i = 0; i < steps.size(); ++i)
                if (i == 0) 
                    cout << steps[i];
                else
                    cout << (steps[i] >= 0 ? " + " : " - ") << abs(steps[i]);
        cout << " = " << det << "\n";
    }
    return det;
}

bool isFirst = true;
vector<long long> res;
void leibniz(vector<int>& p, vector<int>& freePos, int k, int n, int inv, 
    Fenwick& fw, long long& det, const vector<vector<long long>>& A)
{
    if (k == n)
    {
        long long prod = 1;
        if (!isFirst) cout << (inv % 2 == 0 ? " + " : " - ");
        isFirst = false;
        for (int i = 0; i < n; ++i) { prod *= A[i][p[i]]; cout << (i == 0 ? "" : "*") << (A[i][p[i]] < 0 ? "(" : "") << A[i][p[i]] << (A[i][p[i]] < 0 ? ")" : ""); }
        det += (inv % 2 == 0 ? 1 : -1) * prod;
        res.push_back((inv % 2 == 0 ? 1 : -1) * prod);
        return;
        
    }
    for (int i = k; i < n; ++i) {
        int v = freePos[i];
        int curInv = fw.query(v + 1, n - 1);
        
        swap(freePos[k], freePos[i]);
        p[k] = v;
        fw.add(v, 1);

        leibniz(p, freePos, k + 1, n, inv + curInv, fw, det, A);

        p[k] = -1;
        fw.add(v, -1);
        swap(freePos[k], freePos[i]);
    }
}

void print128(__int128_t x) {
    if (x == 0) { cout << 0; }
    if (x < 0) { cout << '-'; x = -x; }
    
    const unsigned __int128 BASE = 1'000'000'000'000'000'000ULL;

    unsigned __int128 ux = x;
    uint64_t low = (uint64_t)(ux % BASE);
    uint64_t hight = (uint64_t)(ux / BASE);

    if (hight > 0)
    {
        cout << hight;
        cout << setw(18) << setfill('0') << low;
    }
    else
        cout << low;
}

void printMatrix128(const vector<vector<__int128_t>>& A, int n)
{
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) { print128(A[i][j]); cout << ' '; }
        cout << '\n';
    }
}

__int128_t gcd(__int128_t a, __int128_t b)
{
    if (b == 0) return a;
    return gcd(b, a % b);
}

__int128_t lcm(__int128_t a, __int128_t b){
    return a / gcd(a, b) * b;
}

__int128_t gauss(vector<vector<__int128_t>>& A, int n)
{
    __int128_t sign = 1, prev = 1;
    auto num = [](__int128_t v){ if (v < 0) cout << '('; print128(v); if (v < 0) cout << ')'; };
    for (int k = 0; k < n; ++k)
    {
        int p = k;
        while (p < n && A[p][k] == 0) ++p;
        if (p == n) {
            printMatrix128(A, n);
            cout << "Определитель матрицы по методу Гаусса: 0 (нулевой столбец)\n";
            return 0;
        }
        if (p != k) {
            swap(A[p], A[k]); sign = -sign;
            cout << "Обмен строк " << k+1 << " и " << p+1 << " (знак меняется)\n";
        }
        if (k + 1 < n) {
            for (int i = k + 1; i < n; ++i) {
                __int128_t aik = A[i][k];
                cout << "(" << i+1 << ")*"; num(A[k][k]);
                cout << " - "; num(aik); cout << "*(" << k+1 << ")";
                if (prev != 1) { cout << ", / "; num(prev); }
                cout << '\n';
                // даже при aik==0 строка масштабируется на pivot/prev — пропускать нельзя!
                for (int j = k + 1; j < n; ++j)
                    A[i][j] = (A[i][j] * A[k][k] - A[k][j] * aik) / prev;
                A[i][k] = 0;
            }
            printMatrix128(A, n);
        }
        prev = A[k][k];
    }
    __int128_t det = sign * A[n-1][n-1];
    cout << "Определитель матрицы по методу Гаусса: ";
    if (sign < 0) { cout << "-("; print128(A[n-1][n-1]); cout << ")"; }
    else print128(A[n-1][n-1]);
    cout << " = "; print128(det); cout << '\n';
    return det;
}

int main(int argc, char* argv[]) {
    // ios_base::sync_with_stdio(0);
    // cin.tie(0);
    // cout.tie(0);

    setlocale(LC_ALL, "ru_RU.UTF-8");
// #ifdef _DEBUG
//     freopen("res.txt", "r", stdout);
// #endif
    string filename = argv[1];
    vector<vector<long long>> A = read(filename);
    int n = A.size();
    cout << "Исходная матрица:\n";
    print(A, n);
    cout << "\n======\nЛаплас\n======\n\n";

    print(A, n);
    uint32_t maskR{}, maskC{};   
    long long resLaplace = laplace(A, n, n, maskR, maskC);

    cout << "\n=======\nЛейбниц\n=======\n\n";
    print(A, n);
    cout << "Определитель матрицы по комбинаторной формуле:\n";
    vector<int> p(n, -1);
    vector<int> free(n);
    for (int i = 0; i < n; ++i) free[i] = i;
    Fenwick fw(n);
    long long det = 0;
    leibniz(p, free, 0, n, 0, fw, det, A);
    cout << " = ";
    for (int i = 0; i < res.size(); ++i) cout << (res[i] >= 0 ? (i == 0 ? "" : " + ") : " - ") << abs(res[i]);
    cout << " = " << det << endl;

    cout << "\n====\nГаус\n====\n\n";
    vector<vector<__int128_t>> AC(n, vector<__int128_t>(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            AC[i][j] = A[i][j];

    __int128_t resGauss = gauss(AC, n);
    cout << endl << endl;
}

// add in launch.json arg "input.txt" or use console run witch args
// use console command "chcp 65001" to set config codepage to utf-8
