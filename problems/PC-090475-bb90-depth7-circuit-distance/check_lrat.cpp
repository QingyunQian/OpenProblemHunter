// Standalone positive-hint RUP/LRAT proof checker (C++20)
// Author: Qingyun Qian
// License: Apache-2.0
//
// Verifies every added lemma by reverse unit propagation (RUP) from original clauses
// and previously derived lemmas only, and accepts ONLY upon deriving the empty clause.
// Does not perform RAT steps or trust any SAT solver status.
#include <bits/stdc++.h>
using namespace std;

static void need(bool b, const string& msg = "invalid input or derivation") {
    if (!b) throw runtime_error(msg);
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    try {
        need(argc == 3, "Usage: check_lrat <formula.cnf> <proof.lrat>");
        ifstream fa(argv[1]), fb(argv[2]);
        need(bool(fa) && bool(fb), "cannot open input file");
        string cnf, tok;
        int n = 0, m = 0;
        while (fa >> tok) {
            if (tok == "c") { getline(fa, tok); continue; }
            if (tok == "p") { need(bool(fa >> cnf >> n >> m) && cnf == "cnf"); break; }
            need(false, "unexpected CNF header token");
        }
        need(n > 0 && m > 0, "invalid CNF header");

        vector<int> lits;
        lits.reserve((size_t)m * 4);
        vector<uint64_t> off(1, 0);
        off.reserve((size_t)m * 4);
        vector<uint32_t> len(1, 0);
        len.reserve((size_t)m * 4);

        auto read_clause = [&](istream& f, vector<int>& out) {
            out.clear();
            int z = 0;
            while (true) {
                need(bool(f >> z) && z >= -n && z <= n, "invalid literal");
                if (z == 0) return;
                out.push_back(z);
            }
        };

        vector<int> buf;
        for (int i = 1; i <= m; i++) {
            read_clause(fa, buf);
            need(!buf.empty(), "empty original clause in CNF");
            off.push_back(lits.size());
            len.push_back(buf.size());
            lits.insert(lits.end(), buf.begin(), buf.end());
        }
        need(!(fa >> tok), "trailing tokens in CNF");

        vector<int> val(n + 1, 0);
        vector<int> trail;
        auto assign = [&](int l) {
            int k = abs(l);
            if (val[k] == l) return;
            need(val[k] == 0, "conflicting assignment");
            val[k] = l;
            trail.push_back(k);
        };

        uint64_t id = 0;
        uint64_t lemmas = 0;
        while (fb >> id) {
            fb >> ws;
            if (fb.peek() == 'd') {
                string dummy;
                getline(fb, dummy); // Retaining previously proved clauses is strictly sound.
                continue;
            }
            need(id == off.size(), "non-sequential LRAT id " + to_string(id));
            read_clause(fb, buf);
            for (int l : buf) assign(-l);
            int64_t h = 0;
            bool conflict = false;
            while (true) {
                need(bool(fb >> h), "missing hint terminator");
                if (h == 0) break;
                need(h > 0 && (uint64_t)h < id, "invalid hint id (positive RUP hints only)");
                if (conflict) continue;
                int unit = 0;
                bool sat = false, many = false;
                uint64_t o = off[h];
                uint32_t ln = len[h];
                for (uint32_t j = 0; j < ln; j++) {
                    int l = lits[o + j];
                    int z = val[abs(l)];
                    if (z == l) { sat = true; break; }
                    if (z == 0) {
                        if (unit && unit != l) many = true;
                        unit = l;
                    }
                }
                if (sat || many) continue;
                if (unit) assign(unit);
                else conflict = true;
            }
            need(conflict, "RUP check failed at clause " + to_string(id));
            lemmas++;
            if (buf.empty()) {
                cout << "VERIFIED UNSAT: empty clause " << id << " (" << lemmas
                     << " RUP steps) from " << m << " original clauses, " << n << " variables\n";
                return 0;
            }
            off.push_back(lits.size());
            len.push_back(buf.size());
            lits.insert(lits.end(), buf.begin(), buf.end());
            for (int k : trail) val[k] = 0;
            trail.clear();
        }
        throw runtime_error("no empty clause derived");
    } catch (const exception& e) {
        cerr << "REJECTED: " << e.what() << "\n";
        return 1;
    }
}
