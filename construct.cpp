#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using namespace std;

constexpr int maxOrder = 9;
constexpr int maxField = 169;
using Row = array<int, maxOrder>;
using Matrix = array<Row, maxOrder>;

struct Field {
    int prime, radicand, scale = 0;
    int sum[maxField][maxField], product[maxField][maxField];
    int negative[maxField], conjugate[maxField], inverse[maxField]{};
    vector<int> twists;

    explicit Field(int modulus) : prime(modulus) {
        vector<bool> squares(prime);
        for (int val = 0; val < prime; ++val) squares[val * val % prime] = true;
        radicand = 2;
        while (squares[radicand]) ++radicand;
        for (int left = 0; left < prime * prime; ++left) {
            int real = left % prime, imag = left / prime;
            conjugate[left] = encode(real, -imag);
            negative[left] = encode(-real, -imag);
            for (int right = 0; right < prime * prime; ++right) {
                int base = right % prime, ext = right / prime;
                sum[left][right] = encode(real + base, imag + ext);
                product[left][right] = encode(real * base + radicand * imag * ext,
                                              real * ext + imag * base);
                if (product[left][right] == 1) inverse[left] = right;
            }
            int norm = product[left][conjugate[left]];
            if (norm == 1) twists.push_back(left);
            if (norm == prime - 1) scale = left;
        }
    }

    int encode(int real, int imag) const {
        return (real + prime) % prime + prime * ((imag + prime) % prime);
    }
};

struct Minor {
    int dimension;
    Row rows, columns;
};

struct Search : Field {
    int order, period, full;
    mt19937 random{35};
    vector<Minor> tests;

    Search(int modulus, int length, int cycle)
        : Field(modulus), order(length), period(cycle), full((1 << order) - 1) {
        for (int dim = 1; dim <= order / 2; ++dim) {
            vector<int> masks;
            for (int mask = 1; mask <= full; ++mask)
                if (__builtin_popcount(mask) == dim) masks.push_back(mask);
            for (int rows : masks) for (int cols : masks) {
                if (canonical(rows, cols, dim)) tests.push_back({dim, indices(rows), indices(cols)});
            }
        }
    }

    Row indices(int mask) const {
        Row result{};
        int count = 0;
        for (int bit = 0; bit < order; ++bit)
            if ((mask >> bit) & 1) result[count++] = bit;
        return result;
    }

    int shift(int index) const {
        return (index + 1) % period == 0 ? index + 1 - period : index + 1;
    }

    int permute(int mask, bool reflect) const {
        int result = 0;
        for (int bit = 0; bit < order; ++bit)
            if ((mask >> bit) & 1) result |= 1 << (reflect ? order - 1 - bit : shift(bit));
        return result;
    }

    bool canonical(int rows, int cols, int dim) const {
        int key = (rows << order) | cols;
        auto smaller = [&](int left, int right) {
            int other = (left << order) | right;
            return other < key || (2 * dim == order && ((1 << (2 * order)) - 1 - other) < key);
        };
        for (int step = 0; step < period; ++step) {
            if (smaller(rows, cols)) return false;
            if (period == order && smaller(permute(cols, true), permute(rows, true))) return false;
            rows = permute(rows, false);
            cols = permute(cols, false);
        }
        return true;
    }

    bool regular(const Matrix &matrix) const {
        for (const auto &test : tests) {
            Matrix block;
            int dim = test.dimension;
            for (int row = 0; row < dim; ++row)
                for (int col = 0; col < dim; ++col)
                    block[row][col] = matrix[test.rows[row]][test.columns[col]];
            for (int col = 0; col < dim; ++col) {
                if (!block[col][col]) return false;
                for (int row = col + 1; row < dim; ++row) {
                    int factor = product[negative[block[row][col]]][inverse[block[col][col]]];
                    for (int pos = col + 1; pos < dim; ++pos)
                        block[row][pos] = sum[block[row][pos]][product[factor][block[col][pos]]];
                }
            }
        }
        return true;
    }

    bool solve(Matrix left, Matrix &right, int width) const {
        for (int col = 0; col < order; ++col) {
            int pivot = col;
            while (pivot < order && !left[pivot][col]) ++pivot;
            if (pivot == order) return false;
            swap(left[col], left[pivot]);
            swap(right[col], right[pivot]);
            int factor = inverse[left[col][col]];
            for (int pos = col + 1; pos < order; ++pos)
                left[col][pos] = product[factor][left[col][pos]];
            for (int pos = 0; pos < width; ++pos)
                right[col][pos] = product[factor][right[col][pos]];
            for (int row = 0; row < order; ++row) if (row != col) {
                int coeff = negative[left[row][col]];
                for (int pos = col + 1; pos < order; ++pos)
                    left[row][pos] = sum[left[row][pos]][product[coeff][left[col][pos]]];
                for (int pos = 0; pos < width; ++pos)
                    right[row][pos] = sum[right[row][pos]][product[coeff][right[col][pos]]];
            }
        }
        return true;
    }

    void extend(Matrix &matrix, int twist) const {
        for (int row = 1; row < order; ++row) {
            matrix[row][0] = product[twist][matrix[row - 1][order - 1]];
            for (int col = 1; col < order; ++col) matrix[row][col] = matrix[row - 1][col - 1];
        }
    }

    bool quotient(Matrix &matrix) {
        Matrix seed{}, column{};
        for (int col = 0; col < order; ++col)
            column[col][0] = seed[0][col] = random() % (prime * prime);
        int twist = twists[random() % twists.size()];
        extend(seed, twist);
        for (auto &row : seed) for (int &entry : row) entry = conjugate[entry];
        if (!solve(seed, column, 1)) return false;
        for (int col = 0; col < order; ++col) matrix[0][col] = product[scale][column[col][0]];
        extend(matrix, twist);
        return true;
    }

    bool cayley(Matrix &matrix) {
        Matrix seed{}, left{};
        for (int row = 0; row < order; ++row) for (int col = 0; col < order; ++col) {
            if (seed[row][col]) continue;
            int first = row, second = col, value = 1 + random() % (prime * prime);
            do {
                seed[first][second] = value;
                first = shift(first);
                second = shift(second);
            } while (first != row);
        }
        for (int row = 0; row < order; ++row) for (int col = 0; col < order; ++col) {
            int skew = sum[seed[row][col] - 1][negative[conjugate[seed[col][row] - 1]]];
            left[row][col] = sum[row == col][skew];
            matrix[row][col] = sum[row == col][negative[skew]];
        }
        if (!solve(left, matrix, order)) return false;
        for (auto &row : matrix) for (int &entry : row) entry = product[scale][entry];
        return true;
    }

    void run() {
        Matrix matrix{};
        for (int trial = 1; trial <= 2000000; ++trial) {
            if (!(period == order ? quotient(matrix) : cayley(matrix)) || !regular(matrix)) continue;
            cerr << "AME(" << 2 * order << ',' << prime << "): trial " << trial
                 << ", " << tests.size() << " minor representatives\n";
            cout << "    {\"n\":" << 2 * order << ",\"q\":" << prime
                 << ",\"format\":\"hermitian\",\"modulus\":[" << prime - radicand << ",0],\"A\":[";
            for (int row = 0; row < order; ++row) {
                cout << (row ? ",\n      [" : "\n      [");
                for (int col = 0; col < order; ++col) cout << (col ? "," : "") << matrix[row][col];
                cout << ']';
            }
            cout << "]}";
            return;
        }
        throw runtime_error("search limit reached");
    }
};

int main() {
    cout << "{\"states\":[\n";
    bool first = true;
    for (auto params : vector<array<int, 3>>{{5,5,5}, {5,6,3}, {7,7,7}, {11,9,9}, {13,9,9}}) {
        if (!first) cout << ",\n";
        first = false;
        Search(params[0], params[1], params[2]).run();
    }
    cout << "\n]}\n";
}
