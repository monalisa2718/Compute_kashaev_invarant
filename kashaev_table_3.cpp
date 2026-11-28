#include <iostream>
#include <vector>
#include <algorithm>
#include <array>
#include <queue>
#include <stdexcept>

#include <triangulation/dim4.h>
#include <triangulation/example4.h>

#include <Eigen/Dense>
#include <assert.h>
#include <flint/flint.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz.h>
#include <map>

#include <numeric>
#include <complex>
#include <cmath>
#include <iomanip>
#include <limits>

using namespace std;
using namespace regina;
using namespace Eigen;

constexpr bool dbug = true;
constexpr int N = 3;

Triangulation<4> T = Example<4>::s2xs2();

const int four = T.size();
const int three = T.countFaces<3>();

// New vertex index -> original vertex index.
vector<vector<int>> perm(four, vector<int>(5, -1));
// Original vertex index -> new vertex index.
vector<vector<int>> vertex_rank(four, vector<int>(5, -1));
// Orientation coefficients.
vector<int> ori(four, 0);
// Whether a candidate permutation has been assigned.
vector<bool> assigned(four, false);
MatrixXi K(2 * four, three);

// Check compatibility across a shared 3-simplex.
bool check_gluing(int i, int f) {
    auto* s = T.simplex(i);
    auto* adj = s->adjacentSimplex(f);

    if (adj == nullptr)
        return true;

    int k = adj->index();

    if (!assigned[i] || !assigned[k])
        return true;

    Perm<5> g = s->adjacentGluing(f);

    for (int a = 0; a < 5; a++) {
        if (a == f)
            continue;

        for (int b = a + 1; b < 5; b++) {
            if (b == f)
                continue;

            bool order_i =
                vertex_rank[i][a] < vertex_rank[i][b];

            bool order_k =
                vertex_rank[k][g[a]] < vertex_rank[k][g[b]];

            if (order_i != order_k)
                return false;
        }
    }

    return true;
}
// Search for compatible permutations by backtracking.
bool search_perm(int i) {
    if (i == four)
        return true;

    array<int, 5> ar = {0, 1, 2, 3, 4};

    do {
        for (int j = 0; j < 5; j++) {
            perm[i][j] = ar[j];
            vertex_rank[i][ar[j]] = j;
        }

        assigned[i] = true;

        bool valid = true;

        for (int f = 0; f < 5; f++) {
            if (!check_gluing(i, f)) {
                valid = false;
                break;
            }
        }

        if (valid && search_perm(i + 1))
            return true;

        assigned[i] = false;

    } while (next_permutation(ar.begin(), ar.end()));

    return false;
}
// Determine a compatible vertex ordering.
void set_perm() {
    fill(assigned.begin(), assigned.end(), false);

    if (!search_perm(0)) {
        throw runtime_error(
            "No compatible local vertex ordering exists."
        );
    }
}
// Check whether all actual gluing maps preserve vertex orders.
bool check_ord() {
    for (int i = 0; i < four; i++) {
        auto* s = T.simplex(i);

        for (int f = 0; f < 5; f++) {
            if (s->adjacentSimplex(f) == nullptr)
                continue;

            Perm<5> g = s->adjacentGluing(f);

            int previous = -1;

            for (int a = 0; a < 5; a++) {
                if (a == f)
                    continue;

                if (g[a] <= previous)
                    return false;

                previous = g[a];
            }
        }
    }

    return true;
}
// Change the actual vertex labellings of T.
void set_ord() {
    auto iso = Isomorphism<4>::identity(T.size());

    for (int i = 0; i < four; i++) {
        Perm<5> p(
            perm[i][0],
            perm[i][1],
            perm[i][2],
            perm[i][3],
            perm[i][4]
        );

        iso.facetPerm(i) = p.inverse();
    }

    T = iso(T);

    if (!check_ord()) {
        throw runtime_error(
            "The new vertex orderings are inconsistent."
        );
    }
}
// Determine the orientation of each 4-simplex.
void set_ori() {
    fill(ori.begin(), ori.end(), 0);

    queue<int> qu;

    for (int root = 0; root < four; root++) {
        if (ori[root] != 0)
            continue;

        ori[root] = 1;
        qu.push(root);

        while (!qu.empty()) {
            int now = qu.front();
            qu.pop();

            auto* s = T.simplex(now);

            for (int f = 0; f < 5; f++) {
                auto* adj = s->adjacentSimplex(f);

                if (adj == nullptr)
                    continue;

                int k = adj->index();

                int sgn = s->adjacentGluing(f).sign();

                int expected = -ori[now] * sgn;

                if (ori[k] == 0) {
                    ori[k] = expected;
                    qu.push(k);
                }
                else if (ori[k] != expected) {
                    throw runtime_error(
                        "T is not orientable."
                    );
                }
            }
        }
    }
}
// Check the consistency of orientation coefficients.
bool check_ori() {
    for (int i = 0; i < four; i++) {
        auto* s = T.simplex(i);

        if (ori[i] != 1 && ori[i] != -1)
            return false;

        for (int f = 0; f < 5; f++) {
            auto* adj = s->adjacentSimplex(f);

            if (adj == nullptr)
                continue;

            int k = adj->index();
            int sgn = s->adjacentGluing(f).sign();

            if (ori[k] != -ori[i] * sgn)
                return false;
        }
    }

    return true;
}

//--------------------------------------------------

static_assert(N >= 2, "N must be at least 2.");

constexpr bool print_all_colorings = true;

using ColoringCount = unsigned long long;

// Generators of the kernel.
vector<vector<int>> basis;

// The additive order of each generator.
vector<int> basis_order;

// Global indices of the five faces of each 4-simplex.
vector<array<int, 5>> face_index(four);

// Number of colorings with weight zeta^h.
vector<ColoringCount> weight_count(N, 0);

ColoringCount coloring_count = 0;


// Return the canonical representative modulo N.
int mod_N(long long a) {
    a %= N;

    if (a < 0)
        a += N;

    return static_cast<int>(a);
}


// Print a vector.
void print_vec(const vector<int>& v) {
    cout << "(";

    for (size_t i = 0; i < v.size(); i++) {
        cout << v[i];

        if (i + 1 < v.size())
            cout << ", ";
    }

    cout << ")";
}


// Construct the coloring condition matrix.
void set_K() {
    K.setZero();

    for (int i = 0; i < four; i++) {

        for (int j = 0; j < 5; j++) {
            face_index[i][j] =
                T.simplex(i)->face<3>(j)->index();
        }

        const int row = 2 * i;

        K(row, face_index[i][0]) += 1;
        K(row, face_index[i][1]) -= 1;
        K(row, face_index[i][2]) += 1;

        K(row + 1, face_index[i][2]) += 1;
        K(row + 1, face_index[i][3]) -= 1;
        K(row + 1, face_index[i][4]) += 1;
    }
}


// Check whether a vector belongs to the kernel of K.
bool check_kernel(const vector<int>& x) {

    if (x.size() != static_cast<size_t>(three))
        return false;

    for (int i = 0; i < K.rows(); i++) {

        int sum = 0;

        for (int j = 0; j < K.cols(); j++) {
            sum = mod_N(
                sum + 1LL * K(i, j) * x[j]
            );
        }

        if (sum != 0)
            return false;
    }

    return true;
}


// Compute generators of ker(K) over Z/NZ.
void set_basis() {

    basis.clear();
    basis_order.clear();

    const int m = K.rows();
    const int n = K.cols();

    fmpz_mat_t K_1, D, U, V;

    fmpz_mat_init(K_1, m, n);
    fmpz_mat_init(D, m, n);
    fmpz_mat_init(U, m, m);
    fmpz_mat_init(V, n, n);

    // Convert the Eigen matrix to a FLINT matrix.
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {

            fmpz_set_si(
                fmpz_mat_entry(K_1, i, j),
                K(i, j)
            );
        }
    }

    // D = U K_1 V.
    fmpz_mat_snf_transform(D, U, V, K_1);

    if (dbug) {
        cout << "\nSmith normal form D:\n";
        fmpz_mat_print_pretty(D);
        cout << endl;
    }

    for (int i = 0; i < n; i++) {

        int d_mod = 0;

        if (i < min(m, n)) {

            // Compute d_i modulo N without converting
            // a potentially large integer to int.
            d_mod = static_cast<int>(
                fmpz_fdiv_ui(
                    fmpz_mat_entry(D, i, i),
                    N
                )
            );
        }

        // g_i = gcd(d_i, N).
        int g = std::gcd(d_mod, N);

        // The corresponding generator is zero.
        if (g == 1)
            continue;

        int factor = N / g;

        vector<int> b(n, 0);

        // b_i = (N / g_i) V e_i mod N.
        for (int j = 0; j < n; j++) {

            int v_mod = static_cast<int>(
                fmpz_fdiv_ui(
                    fmpz_mat_entry(V, j, i),
                    N
                )
            );

            b[j] = mod_N(1LL * factor * v_mod);
        }

        basis.push_back(b);
        basis_order.push_back(g);
    }

    // Release FLINT matrices.
    fmpz_mat_clear(K_1);
    fmpz_mat_clear(D);
    fmpz_mat_clear(U);
    fmpz_mat_clear(V);

    // Verify the computed generators.
    for (const auto& b : basis) {

        if (!check_kernel(b)) {
            throw runtime_error(
                "A computed generator is not in the kernel."
            );
        }
    }
}


// Compute the cardinality of the kernel.
ColoringCount kernel_size() {

    ColoringCount result = 1;

    for (int g : basis_order) {

        if (result >
            numeric_limits<ColoringCount>::max() / g) {

            throw overflow_error(
                "The number of colorings is too large."
            );
        }

        result *= g;
    }

    return result;
}


// Print generators of the kernel.
void print_basis() {

    cout << "\n===== Kernel basis =====\n";

    cout << "Number of generators: "
         << basis.size() << endl;

    for (size_t i = 0; i < basis.size(); i++) {

        cout << "b_" << i << " = ";

        print_vec(basis[i]);

        cout << "   order = "
             << basis_order[i] << endl;
    }

    cout << "Number of permitted colorings: "
         << kernel_size() << endl;
}


// Compute q(x) such that W(x) = zeta^q(x).
int weight_exponent(const vector<int>& x) {

    int h = 0;

    for (int i = 0; i < four; i++) {

        int c0 = x[face_index[i][0]];
        int c4 = x[face_index[i][4]];

        h = mod_N(
            h + 1LL * ori[i] * c0 * c4
        );
    }

    return h;
}


// Compute zeta^h as a complex number.
complex<long double> root_of_unity(int h) {

    const long double pi = acos(-1.0L);

    long double theta =
        2.0L * pi * mod_N(h) / N;

    return {
        cos(theta),
        sin(theta)
    };
}


// Process one permitted coloring.
void process_coloring(
    const vector<int>& x,
    const vector<int>& coeff
) {

    int h = weight_exponent(x);

    coloring_count++;
    weight_count[h]++;

    if (!print_all_colorings)
        return;

    cout << "Coloring " << coloring_count << ": ";

    print_vec(x);

    cout << "   coefficients = ";

    print_vec(coeff);

    cout << "   weight = zeta^" << h;

    cout << " = " << root_of_unity(h);

    cout << '\n';
}


// Recursively enumerate all elements of the kernel.
//
// x = a_0 b_0 + ... + a_(r-1) b_(r-1).
//
// 0 <= a_i < basis_order[i].
void enumerate_kernel(
    size_t depth,
    vector<int>& x,
    vector<int>& coeff
) {

    // All coefficients have been determined.
    if (depth == basis.size()) {

        process_coloring(x, coeff);

        return;
    }

    const int g = basis_order[depth];

    for (int a = 0; a < g; a++) {

        coeff[depth] = a;

        enumerate_kernel(
            depth + 1,
            x,
            coeff
        );

        // Prepare the next coloring by adding b_depth.
        for (int j = 0; j < three; j++) {

            x[j] = mod_N(
                1LL * x[j] + basis[depth][j]
            );
        }
    }

    // Since g * b_depth = 0,
    // x has returned to its original value.

    coeff[depth] = 0;
}


// Enumerate all permitted colorings.
void calculate_colorings() {

    coloring_count = 0;

    fill(
        weight_count.begin(),
        weight_count.end(),
        0
    );

    ColoringCount expected = kernel_size();

    vector<int> x(three, 0);
    vector<int> coeff(basis.size(), 0);

    cout << "\n===== Permitted colorings =====\n";

    enumerate_kernel(0, x, coeff);

    if (coloring_count != expected) {

        throw runtime_error(
            "The number of enumerated colorings is incorrect."
        );
    }
}


// Compute and print the Kashaev invariant.
void calculate_kashaev() {

    const int zero = T.countFaces<0>();

    const long double normalizing_exponent =
        -static_cast<long double>(zero)
        - static_cast<long double>(four) / 2.0L;

    const long double normalization = pow(
        static_cast<long double>(N),
        normalizing_exponent
    );

    complex<long double> state_sum(0.0L, 0.0L);

    cout << "\n===== Weight distribution =====\n";

    for (int h = 0; h < N; h++) {

        cout << "zeta^" << h
             << " : " << weight_count[h]
             << " colorings\n";

        state_sum +=
            static_cast<long double>(weight_count[h])
            * root_of_unity(h);
    }

    complex<long double> invariant =
        normalization * state_sum;

    cout << "\n===== Kashaev invariant =====\n";

    cout << "N = " << N << endl;

    cout << "Number of vertices = "
         << zero << endl;

    cout << "Number of tetrahedra = "
         << three << endl;

    cout << "Number of pentachora = "
         << four << endl;

    cout << "Number of colorings = "
         << coloring_count << endl;

    cout << "Euler characteristic = "
         << T.eulerCharTri() << endl;

    cout << "\nExact expression:\n";

    cout << "K_N(M) = "
         << N << "^(" << normalizing_exponent << ")"
         << " * (";

    for (int h = 0; h < N; h++) {

        if (h != 0)
            cout << " + ";

        cout << weight_count[h]
             << "*zeta^" << h;
    }

    cout << ")\n";

    cout << setprecision(16);

    cout << "\nUnnormalized state sum = "
         << state_sum << endl;

    cout << "Normalization factor = "
         << normalization << endl;

    cout << "Kashaev invariant = "
         << invariant << endl;
}

//--------------------------------------------------

int main() {

    try {

        if (!T.isValid() || !T.isClosed()) {
            throw runtime_error(
                "T must be a valid closed triangulation."
            );
        }

        cout << boolalpha;
        cout << setprecision(10);

        // Step 1: Vertex ordering.
        set_perm();
        set_ord();

        // Step 2: Orientations.
        set_ori();

        cout << "Order-preserving gluings: "
             << check_ord() << endl;

        cout << "Consistent orientations: "
             << check_ori() << endl;

        if (!check_ord() || !check_ori()) {
            throw runtime_error(
                "Inconsistent ordering or orientation."
            );
        }

        // Step 3: Construct the coloring matrix.
        set_K();

        if (dbug) {
            cout << "\n===== Coloring matrix K =====\n";
            cout << K << endl;
        }

        // Step 4: Compute the kernel basis.
        set_basis();

        print_basis();

        // Step 5: Enumerate all permitted colorings.
        calculate_colorings();

        // Step 6: Calculate the Kashaev invariant.
        calculate_kashaev();

        cout << T.detail() << endl;

    }
    catch (const exception& e) {

        cerr << "Error: " << e.what() << endl;

        return 1;
    }

    return 0;
}