#include <bits/stdc++.h>
using namespace std;

struct Term {
    long long a; // coefficient
    int b, c, d; // exponents for x, sin, cos
};

struct Poly {
    vector<Term> t;

    void simplify() {
        // merge like terms by (b,c,d)
        map<tuple<int,int,int>, long long> mp;
        for (auto &x : t) {
            if (x.a == 0) continue;
            mp[make_tuple(x.b, x.c, x.d)] += x.a;
        }
        t.clear();
        for (auto &kv : mp) {
            long long a = kv.second;
            if (a == 0) continue;
            auto key = kv.first;
            t.push_back(Term{a, get<0>(key), get<1>(key), get<2>(key)});
        }
        // sort by (b desc, c desc, d desc)
        sort(t.begin(), t.end(), [](const Term &x, const Term &y){
            if (x.b != y.b) return x.b > y.b;
            if (x.c != y.c) return x.c > y.c;
            return x.d > y.d;
        });
    }

    static Poly fromInt(long long v) {
        Poly p;
        if (v != 0) p.t.push_back(Term{v,0,0,0});
        return p;
    }

    static Poly fromVar(int bx, int cs, int dc) {
        Poly p;
        p.t.push_back(Term{1, bx, cs, dc});
        return p;
    }

    Poly operator+(const Poly &o) const {
        Poly r;
        r.t.reserve(t.size()+o.t.size());
        r.t.insert(r.t.end(), t.begin(), t.end());
        r.t.insert(r.t.end(), o.t.begin(), o.t.end());
        r.simplify();
        return r;
        }

    Poly operator-(const Poly &o) const {
        Poly r;
        r.t.reserve(t.size()+o.t.size());
        r.t.insert(r.t.end(), t.begin(), t.end());
        for (auto &x : o.t) r.t.push_back(Term{-x.a, x.b, x.c, x.d});
        r.simplify();
        return r;
    }

    Poly operator*(const Poly &o) const {
        Poly r;
        for (auto &x : t) {
            for (auto &y : o.t) {
                long long na = x.a * y.a;
                int nb = x.b + y.b;
                int nc = x.c + y.c;
                int nd = x.d + y.d;
                r.t.push_back(Term{na, nb, nc, nd});
            }
        }
        r.simplify();
        return r;
    }

    Poly derivate() const {
        Poly r;
        for (auto &x : t) {
            // d/dx of a*x^b sin^c cos^d = a*b*x^{b-1} sin^c cos^d + a*c*x^b sin^{c-1} cos^{d+1} - a*d*x^b sin^{c+1} cos^{d-1}
            if (x.b > 0) r.t.push_back(Term{x.a * x.b, x.b - 1, x.c, x.d});
            if (x.c > 0) r.t.push_back(Term{x.a * x.c, x.b, x.c - 1, x.d + 1});
            if (x.d > 0) r.t.push_back(Term{-x.a * x.d, x.b, x.c + 1, x.d - 1});
        }
        r.simplify();
        return r;
    }

    bool isZero() const { return t.empty(); }

    bool isOne() const { return t.size()==1 && t[0].a==1 && t[0].b==0 && t[0].c==0 && t[0].d==0; }

    string toString() const {
        if (isZero()) return string("0");
        // Ensure simplified and ordered
        // Copy to local and sort just in case
        vector<Term> vt = t;
        sort(vt.begin(), vt.end(), [](const Term &x, const Term &y){
            if (x.b != y.b) return x.b > y.b;
            if (x.c != y.c) return x.c > y.c;
            return x.d > y.d;
        });
        string out;
        for (size_t i=0;i<vt.size();++i) {
            long long a = vt[i].a;
            int b = vt[i].b, c = vt[i].c, d = vt[i].d;
            bool isConst = (b==0 && c==0 && d==0);
            if (i==0) {
                if (a<0) out.push_back('-');
            } else {
                out.push_back(a>=0?'+':'-');
            }
            long long av = llabs(a);
            bool printedCoeff = false;
            if (isConst) {
                out += to_string(av);
                continue;
            }
            if (av != 1) {
                out += to_string(av);
                printedCoeff = true;
            }
            auto emit_var = [&](const string &name, int exp, bool isTrig){
                if (exp<=0) return;
                if (name=="x") {
                    out += 'x';
                    if (exp>1) { out += '^'; out += to_string(exp); }
                } else if (name=="sin") {
                    out += "sin";
                    if (exp>1) { out += '^'; out += to_string(exp); }
                    out += 'x';
                } else if (name=="cos") {
                    out += "cos";
                    if (exp>1) { out += '^'; out += to_string(exp); }
                    out += 'x';
                }
            };
            emit_var("x", b, false);
            emit_var("sin", c, true);
            emit_var("cos", d, true);
        }
        return out;
    }
};

struct Frac {
    Poly p, q; // p/q
    static Frac fromPoly(const Poly &pp) { Frac f; f.p = pp; f.q = Poly::fromInt(1); return f; }
    static Frac fromInt(long long v) { Frac f; f.p = Poly::fromInt(v); f.q = Poly::fromInt(1); return f; }

    Frac() {}

    Frac(const Poly &pp, const Poly &qq) { p = pp; q = qq; }

    Frac operator+(const Frac &o) const {
        // (p/q) + (r/s) = (p*s + r*q) / (q*s)
        Poly np = (p * o.q) + (o.p * q);
        Poly nq = q * o.q;
        return Frac(np, nq);
    }
    Frac operator-(const Frac &o) const {
        Poly np = (p * o.q) - (o.p * q);
        Poly nq = q * o.q;
        return Frac(np, nq);
    }
    Frac operator*(const Frac &o) const {
        Poly np = p * o.p;
        Poly nq = q * o.q;
        return Frac(np, nq);
    }
    Frac operator/(const Frac &o) const {
        Poly np = p * o.q;
        Poly nq = q * o.p;
        return Frac(np, nq);
    }
    Frac derivate() const {
        // (p/q)' = (p'*q - q'*p) / (q*q)
        Poly dp = p.derivate();
        Poly dq = q.derivate();
        Poly num = (dp * q) - (dq * p);
        Poly den = q * q;
        return Frac(num, den);
    }

    string toString() const {
        Poly sp = p; Poly sq = q; sp.simplify(); sq.simplify();
        if (sp.isZero()) return string("0");
        if (sq.isOne()) return sp.toString();
        string s1 = sp.toString();
        string s2 = sq.toString();
        bool paren1 = sp.t.size() > 1;
        bool paren2 = sq.t.size() > 1;
        string out;
        if (paren1) { out.push_back('('); out += s1; out.push_back(')'); }
        else { out += s1; }
        out.push_back('/');
        if (paren2) { out.push_back('('); out += s2; out.push_back(')'); }
        else { out += s2; }
        return out;
    }
};

struct Parser {
    string s; int n; int i;
    Parser(const string &str): s(str), n((int)str.size()), i(0) {}

    bool eof() const { return i>=n; }
    char peek() const { return i<n? s[i] : '\0'; }
    char get() { return i<n? s[i++] : '\0'; }

    void skipSpaces(){ while(i<n && isspace((unsigned char)s[i])) ++i; }

    bool startsAtomAhead() {
        // Only checks for tokens that can start an atom without leading sign
        // Used by parseProduct to decide implicit multiplication boundaries.
        skipSpaces();
        if (i>=n) return false;
        char c = s[i];
        // Do NOT treat '+' or '-' as implicit-multiplication starters; they belong to higher-precedence sum level
        return (c == '(' || c == 'x' || c == 's' || c == 'c' || isdigit((unsigned char)c));
    }

    long long parseNumber() {
        skipSpaces();
        long long val = 0;
        bool has = false;
        while(i<n && isdigit((unsigned char)s[i])){ has=true; val = val*10 + (s[i]-'0'); ++i; }
        if (!has) return 0; // shouldn't happen for our uses
        return val;
    }

    int parseUnsigned() { return (int)parseNumber(); }

    // Parse an atom, with optional leading unary +/-
    Frac parseAtom() {
        skipSpaces();
        int sign = 1;
        // unary signs
        while (i<n && (s[i]=='+' || s[i]=='-')) {
            if (s[i]=='-') sign = -sign;
            ++i; skipSpaces();
        }
        skipSpaces();
        if (i<n && s[i]=='(') {
            ++i; // '('
            Frac inside = parseExpr();
            skipSpaces();
            if (i<n && s[i]==')') ++i; // consume ')'
            if (sign==-1) {
                // multiply by -1
                return Frac( (Poly::fromInt(-1) * inside.p), inside.q );
            }
            return inside;
        }
        // number
        if (i<n && isdigit((unsigned char)s[i])) {
            long long v = parseNumber();
            v *= sign;
            return Frac::fromInt(v);
        }
        // sin or cos or x
        if (i+2 < n && s.compare(i,3,"sin")==0) {
            i += 3;
            int exp = 1;
            if (i<n && s[i]=='^') { ++i; exp = parseUnsigned(); }
            // must follow by 'x'
            if (i<n && s[i]=='x') ++i;
            Poly p = Poly::fromVar(0, exp, 0);
            if (sign==-1) p = Poly::fromInt(-1) * p;
            return Frac::fromPoly(p);
        }
        if (i+2 < n && s.compare(i,3,"cos")==0) {
            i += 3;
            int exp = 1;
            if (i<n && s[i]=='^') { ++i; exp = parseUnsigned(); }
            if (i<n && s[i]=='x') ++i;
            Poly p = Poly::fromVar(0, 0, exp);
            if (sign==-1) p = Poly::fromInt(-1) * p;
            return Frac::fromPoly(p);
        }
        if (i<n && s[i]=='x') {
            ++i;
            int exp = 1;
            if (i<n && s[i]=='^') { ++i; exp = parseUnsigned(); }
            Poly p = Poly::fromVar(exp, 0, 0);
            if (sign==-1) p = Poly::fromInt(-1) * p;
            return Frac::fromPoly(p);
        }
        // Fallback: treat as zero
        return Frac::fromInt(0);
    }

    // parse consecutive atoms forming an implicit-multiplication chain (higher precedence than * and /)
    Frac parseChain() {
        Frac left = parseAtom();
        while (true) {
            if (!startsAtomAhead()) break;
            Frac r = parseAtom();
            left = left * r;
        }
        return left;
    }

    // parse product/division where implicit chains have higher precedence
    Frac parseProduct() {
        Frac left = parseChain();
        while (true) {
            skipSpaces();
            if (i>=n) break;
            if (s[i]=='*') { ++i; Frac r = parseChain(); left = left * r; }
            else if (s[i]=='/') { ++i; Frac r = parseChain(); left = left / r; }
            else break;
        }
        return left;
    }

    // parse sum/difference
    Frac parseExpr() {
        Frac left = parseProduct();
        while (true) {
            skipSpaces();
            if (i>=n) break;
            if (s[i]=='+') { ++i; Frac r = parseProduct(); left = left + r; }
            else if (s[i]=='-') { ++i; Frac r = parseProduct(); left = left - r; }
            else break;
        }
        return left;
    }
};

int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    string expr;
    if (!std::getline(cin, expr)) return 0;
    Parser p(expr);
    Frac f = p.parseExpr();
    Frac df = f.derivate();
    cout << f.toString() << "\n";
    cout << df.toString() << "\n";
    return 0;
}
