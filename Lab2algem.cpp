#define _CRT_SECURE_NO_WARNINGS
#include <locale.h>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cstdint>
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
    if (expand_by_row)
        for (int i = 0; i < fixed_idx; ++i)
            if (!(maskR & (1u << i))) v_fixed++;
    else 
        for (int j = 0; j < fixed_idx; ++j)
            if (!(maskC & (1u << j))) v_fixed++;

    int v_moving = 0;

    for (int k = 0; k < N; ++k) 
    {
        int r = expand_by_row ? fixed_idx : k;
        int c = expand_by_row ? k : fixed_idx;
        uint32_t iter_mask = expand_by_row ? maskC : maskR;

        if (A[r][c] == 0 || (iter_mask & (1u << k))) continue;
        
        int sign = ((v_fixed + v_moving) % 2 == 0) ? 1 : -1; 
        
        long long minor_det = laplace(A, N, n - 1, maskR | (1u << r), maskC | (1u << c));
        long long term = sign * A[r][c] * minor_det;

        det += term;
        if (N == n) steps.push_back(term);

        if (N == n) { cout << (sign * A[r][c]) << "\n"; print(A, N, maskR | (1u << r), maskC | (1u << c)); cout << "= " << sign * A[r][c] << "*" << (minor_det >= 0 ? "" : "(") << minor_det << (minor_det >= 0 ? "" : ")") << " = " << term << "\n"; }
        
        v_moving++;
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
void leibniz(vector<int>& p, uint32_t& mask, int n, int inv, 
    Fenwick& fw, long long& det, const vector<vector<long long>>& A)
{
    if (p.size() == n)
    {
        long long prod = 1;
        if (!isFirst) cout << (inv % 2 == 0 ? " + " : " - ");
        isFirst = false;
        for (int i = 0; i < n; ++i) { prod *= A[i][p[i]]; cout << (i == 0 ? "" : "*") << (A[i][p[i]] < 0 ? "(" : "") << A[i][p[i]] << (A[i][p[i]] < 0 ? ")" : ""); }
        det += (inv % 2 == 0 ? 1 : -1) * prod;
        res.push_back((inv % 2 == 0 ? 1 : -1) * prod);
        return;
        
    }
    for (int i = 0; i < n; ++i)
        if (!(mask & (1 << i)))
        {
            int curInv = fw.query(i + 1, n - 1);
            mask |= (1 << i);
            fw.add(i, 1);
            p.push_back(i);

            leibniz(p, mask, n, inv + curInv, fw, det, A);

            p.pop_back();
            fw.add(i, -1);
            mask ^= (1 << i);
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
    __int128_t det_sign = 1;
    __int128_t det_dactor = 1;
    
    for (int k = 0; k < n; ++k)
    {
        int best_i = k;
        __int128_t best_g = A[k][k];
        for (int i = k + 1; i < n; ++i)
        {
            __int128_t g = gcd(abs(A[k][k]), abs(A[i][k]));
            if (g > best_g) { best_g = A[i][k], best_i = i; }
        }

        if (best_i != k)
        {
            swap(A[best_i], A[k]);
            det_sign
        }

        if (A[k][k] == 0) return 0;

        for (int i = k + 1; i < n; ++i)
        {
            if (A[i][k] == 0;)
        }
    }
}

int main(int argc, char* argv[]) {
    // ios_base::sync_with_stdio(0);
    // cin.tie(0);
    // cout.tie(0);
    setlocale(LC_ALL, "ru_RU.UTF-8");
#ifdef _DEBUG
    freopen("res.txt", "r", stdout);
#endif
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
    long long det = 0;
    vector<int> p;
    Fenwick fw(n);
    uint32_t mask{};
    print(A, n);
    cout << "Определитель матрицы по комбинаторной формуле:\n";
    leibniz(p, mask, n, 0, fw, det, A);
    cout << " = ";
    for (int i = 0; i < res.size(); ++i) cout << (res[i] >= 0 ? (i == 0 ? "" : " + ") : " - ") << abs(res[i]);
    cout << " = " << det << endl;

    cout << "\n====\nГаус\n====\n\n";
    __int128_t a = 0;
    print128(a + 1);
    cout << endl;
}

// add in launch.json arg "input.txt" or use console run witch args
