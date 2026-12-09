// =============================================================================
// double_grating_solver.cpp
//
// 双光栅装调：单周期一维近轴（Fresnel / 傅里叶角谱）衍射求解器
//
// 物理模型（无量纲，周期 d 归一化为 1，u = x/d）：
//   * 均匀平面波垂直入射，前片入射功率按单周期归一化为 P_in = 1。
//   * 两片同周期，开口比 r1,r2 ∈ [0.1,0.9]；零偏时两片开口左缘都在 u=0。
//   * 间距档 k ∈ [0,128]，物理间距 z = (k/128) * z_T，
//     其中完整自成像（Talbot）距离 z_T = 2 d^2 / λ。
//     近轴下第 m 个傅里叶谐波的传播相位为
//         p_m = exp(-i π λ z m^2 / d^2) = exp(-i 2π k m^2 / 128)。
//     k=0   -> p_m = 1                 （零距接触）
//     k=64  -> p_m = (-1)^m            （半自成像，像平移半周期）
//     k=32  -> p_even=1, p_odd=-i      （四分之一自成像）
//   * 每个周期用 N（采样数，2 的幂，64..65536）个等距网格点做 FFT 传播；
//     横移曲线在一周期内固定取 64 个等距位置 s_j = j/64, j=0..63，
//     因 64 | N，每个横移恰好对应整数个网格循环移位。
//   * 第 j 个横移的双片透射功率（以前片入射功率为单位）：
//         T_j = (1/N) Σ_i |E_z[i]|^2 * g2[(i - off_j) mod N]
//     其中 E_z 是前片透过场传播到后片平面的复场，g2 是后片二进制开口。
//
// 功率漂移守卫：无损近轴传播必须满足 Parseval 功率守恒。
//   P1   = (1/N) Σ |g1[i]|^2        （前片出射功率）
//   P_arr= (1/N) Σ |E_z[i]|^2       （到达后片平面的功率）
//   drift = |P_arr - P1| / max(P1, eps)
//   drift > 1e-9 即判定求解不可信：返回 ok=false / POWER_DRIFT，不带曲线，
//   由 Flask 接口报错、前端撤下曲线。
//
// 接口：
//   solver            从 stdin 读一个 JSON 请求，stdout 输出一个 JSON 结果
//                     单档：{"r1","r2","gear","samples"} -> 64 点曲线/峰
//                     整档扫描：再加 "gear_start"/"gear_end"（或 k_start/k_end、
//                     gear_range:[lo,hi] 等别名）-> 64 格跨档最低功率 min_curve、
//                     min_gears、recommended（1e-11 并列容差）与 scan.drift_gears；
//                     任一档漂移超限返回 ok:false/POWER_DRIFT（带超限档，无最低值）
//   solver --selftest 运行内置解析/FFT/守卫/样例/批量扫描自检（ASan 友好）
//
// 仅依赖 C++17 标准库；FFT 为内置迭代 radix-2，单线程、确定性。
// 整档扫描相对逐档单跑的三项加速：前片 FFT 全轮只做一次、相位按
// m^2 mod 128 查预计算表（无逐桶三角函数）、64 横移相关改为块折叠精确重排。
// =============================================================================

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <map>
#include <limits>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <utility>
#include <vector>

// 本文件为单文件确定性求解器；热路径（FFT/相位/相关）在普通 -O2 命令行下
// 也启用 GCC O3（Makefile/Docker 同样以 -O3 构建）。不使用 fast-math，
// 运算顺序保持固定，结果可逐位复现。
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("O3")
#endif

namespace dg {

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr int kShiftCount = 64;          // 页面固定的横移位置数
constexpr double kDriftLimit = 1e-9;     // 两片之间功率相对漂移阈值
constexpr double kPeakTol = 1e-11;       // 最高点评分并列容差（绝对透射率）

using Complex = std::complex<double>;

// ---------------------------------------------------------------------------
// 极小 JSON 解析器（只覆盖本求解器需要的子集）
// ---------------------------------------------------------------------------
struct JsonValue {
    enum Type { NUL, BOOL, NUM, STR, ARR, OBJ } type = NUL;
    bool boolean = false;
    double number = 0.0;
    std::string str;
    std::vector<JsonValue> arr;
    std::map<std::string, JsonValue> obj;
};

class JsonParser {
public:
    explicit JsonParser(const std::string& text) : s_(text) {}

    bool parse(JsonValue& out) {
        skipWs();
        if (!parseValue(out)) return false;
        skipWs();
        return pos_ >= s_.size();
    }

    const std::string& error() const { return err_; }

private:
    const std::string& s_;
    size_t pos_ = 0;
    std::string err_;

    void fail(const std::string& m) { if (err_.empty()) err_ = m; }

    void skipWs() {
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') ++pos_;
            else break;
        }
    }

    char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }

    bool consume(char c) {
        skipWs();
        if (peek() != c) { fail(std::string("expected '") + c + "'"); return false; }
        ++pos_;
        return true;
    }

    bool parseValue(JsonValue& v) {
        skipWs();
        if (pos_ >= s_.size()) { fail("unexpected end"); return false; }
        char c = s_[pos_];
        if (c == '{') return parseObject(v);
        if (c == '[') return parseArray(v);
        if (c == '"') { v.type = JsonValue::STR; return parseString(v.str); }
        if (c == 't' || c == 'f') return parseBool(v);
        if (c == 'n') return parseNull(v);
        return parseNumber(v);
    }

    bool parseObject(JsonValue& v) {
        v.type = JsonValue::OBJ;
        ++pos_;  // {
        skipWs();
        if (peek() == '}') { ++pos_; return true; }
        while (true) {
            skipWs();
            if (peek() != '"') { fail("object key must be string"); return false; }
            std::string key;
            if (!parseString(key)) return false;
            if (!consume(':')) return false;
            JsonValue val;
            if (!parseValue(val)) return false;
            v.obj.emplace(std::move(key), std::move(val));
            skipWs();
            char c = peek();
            if (c == ',') { ++pos_; continue; }
            if (c == '}') { ++pos_; return true; }
            fail("expected ',' or '}'"); return false;
        }
    }

    bool parseArray(JsonValue& v) {
        v.type = JsonValue::ARR;
        ++pos_;  // [
        skipWs();
        if (peek() == ']') { ++pos_; return true; }
        while (true) {
            JsonValue val;
            if (!parseValue(val)) return false;
            v.arr.push_back(std::move(val));
            skipWs();
            char c = peek();
            if (c == ',') { ++pos_; continue; }
            if (c == ']') { ++pos_; return true; }
            fail("expected ',' or ']'"); return false;
        }
    }

    bool parseString(std::string& out) {
        ++pos_;  // opening quote
        while (pos_ < s_.size()) {
            char c = s_[pos_++];
            if (c == '"') return true;
            if (c == '\\') {
                if (pos_ >= s_.size()) { fail("bad escape"); return false; }
                char e = s_[pos_++];
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        if (pos_ + 4 > s_.size()) { fail("bad \\u"); return false; }
                        unsigned code = 0;
                        for (int i = 0; i < 4; ++i) {
                            char h = s_[pos_++];
                            code <<= 4;
                            if (h >= '0' && h <= '9') code |= unsigned(h - '0');
                            else if (h >= 'a' && h <= 'f') code |= unsigned(h - 'a' + 10);
                            else if (h >= 'A' && h <= 'F') code |= unsigned(h - 'A' + 10);
                            else { fail("bad hex in \\u"); return false; }
                        }
                        if (code < 0x80) out.push_back(char(code));
                        else {  // 仅需基本 BMP 的简单 UTF-8 编码
                            if (code < 0x800) {
                                out.push_back(char(0xC0 | (code >> 6)));
                                out.push_back(char(0x80 | (code & 0x3F)));
                            } else {
                                out.push_back(char(0xE0 | (code >> 12)));
                                out.push_back(char(0x80 | ((code >> 6) & 0x3F)));
                                out.push_back(char(0x80 | (code & 0x3F)));
                            }
                        }
                        break;
                    }
                    default: fail("bad escape char"); return false;
                }
            } else {
                out.push_back(c);
            }
        }
        fail("unterminated string");
        return false;
    }

    bool parseBool(JsonValue& v) {
        if (s_.compare(pos_, 4, "true") == 0) { v.type = JsonValue::BOOL; v.boolean = true; pos_ += 4; return true; }
        if (s_.compare(pos_, 5, "false") == 0) { v.type = JsonValue::BOOL; v.boolean = false; pos_ += 5; return true; }
        fail("bad literal"); return false;
    }

    bool parseNull(JsonValue& v) {
        if (s_.compare(pos_, 4, "null") == 0) { v.type = JsonValue::NUL; pos_ += 4; return true; }
        fail("bad literal"); return false;
    }

    bool parseNumber(JsonValue& v) {
        size_t start = pos_;
        if (peek() == '-' || peek() == '+') ++pos_;
        bool anyDigit = false;
        while (pos_ < s_.size()) {
            char c = s_[pos_];
            if ((c >= '0' && c <= '9') || c == '.' || c == 'e' || c == 'E' || c == '+' || c == '-') {
                if (c >= '0' && c <= '9') anyDigit = true;
                ++pos_;
            } else break;
        }
        if (!anyDigit) { fail("bad number"); return false; }
        v.type = JsonValue::NUM;
        try {
            v.number = std::stod(s_.substr(start, pos_ - start));
        } catch (...) {
            fail("number out of range");
            return false;
        }
        return std::isfinite(v.number);
    }
};

std::string jsonEscape(const std::string& in) {
    std::string out;
    out.reserve(in.size() + 8);
    for (unsigned char c : in) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else out.push_back(char(c));
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 请求 / 结果
// ---------------------------------------------------------------------------
struct Request {
    double r1 = 0.24;
    double r2 = 0.22;
    int gear = 0;
    int samples = 2048;
};

// 整档扫描范围（含首尾；0～128）。present=false 表示普通单档请求。
struct ScanRange {
    int start = 0;
    int end = 128;
    bool present = false;
};

struct BatchRequest {
    double r1 = 0.6;
    double r2 = 0.45;
    int samples = 65536;
    ScanRange range;
};

struct Peak {
    int index = 0;          // 0..63
    double shift = 0.0;     // j/64，以周期为单位的横移分数 s = δ/d
    double transmission = 0.0;
};

struct Result {
    bool ok = true;
    std::string errorCode;
    std::string errorMessage;

    Request req;
    std::vector<double> shifts;
    std::vector<double> curve;
    std::vector<Peak> peaks;
    double maxTransmission = 0.0;

    double solveMs = 0.0;
    long long peakRssKb = 0;        // getrusage RUSAGE_SELF ru_maxrss（可能含启动 fork 窗口）
    long long vmHwmKb = 0;          // /proc/self/status VmHWM（求解器镜像自身峰值 RSS）

    double powerAfterGrating1 = 0.0;  // P1，归一化
    double powerAtGrating2 = 0.0;     // P_arr
    double powerDrift = 0.0;          // 相对漂移
};

bool isPowerOfTwoInt(int x) { return x > 0 && (x & (x - 1)) == 0; }

bool validateRequest(const Request& r, std::string& err) {
    if (!std::isfinite(r.r1) || r.r1 < 0.1 || r.r1 > 0.9) {
        err = "前片开口比 r1 必须在 0.1～0.9 之间"; return false;
    }
    if (!std::isfinite(r.r2) || r.r2 < 0.1 || r.r2 > 0.9) {
        err = "后片开口比 r2 必须在 0.1～0.9 之间"; return false;
    }
    if (r.gear < 0 || r.gear > 128) {
        err = "间距档 k 必须是 0～128 的整数（每档为完整自成像距离的 1/128）"; return false;
    }
    if (r.samples < 64 || r.samples > 65536 || !isPowerOfTwoInt(r.samples)) {
        err = "采样数 N 必须是 64～65536 之间的 2 的幂"; return false;
    }
    return true;
}

bool jsonNumberField(const JsonValue& root,
                     std::initializer_list<const char*> keys,
                     double& out, bool& present, std::string& err) {
    for (const char* key : keys) {
        auto it = root.obj.find(key);
        if (it == root.obj.end()) continue;
        if (it->second.type != JsonValue::NUM) {
            err = std::string("字段 ") + key + " 必须是数字";
            return false;
        }
        out = it->second.number;
        present = true;
        return true;
    }
    return true;
}

bool requestFromJson(const std::string& text, Request& req, std::string& err) {
    JsonValue root;
    JsonParser parser(text);
    if (!parser.parse(root) || root.type != JsonValue::OBJ) {
        err = "请求体不是合法 JSON 对象：" + parser.error();
        return false;
    }
    auto getNum = [&](const char* key, double& out, bool required) -> bool {
        auto it = root.obj.find(key);
        if (it == root.obj.end()) {
            if (required) { err = std::string("缺少字段 ") + key; return false; }
            return true;
        }
        if (it->second.type != JsonValue::NUM) { err = std::string("字段 ") + key + " 必须是数字"; return false; }
        out = it->second.number;
        return true;
    };
    if (!getNum("r1", req.r1, true)) return false;
    if (!getNum("r2", req.r2, true)) return false;
    double gearD = 0, nD = 0;
    bool gearPresent = false;
    if (!jsonNumberField(root, {"gear", "k"}, gearD, gearPresent, err)) return false;
    if (!getNum("samples", nD, true)) return false;
    if (gearPresent && std::floor(gearD) != gearD) { err = "间距档 gear 必须是整数"; return false; }
    if (std::floor(nD) != nD) { err = "采样数 samples 必须是整数"; return false; }
    if (gearPresent) req.gear = static_cast<int>(gearD);
    req.samples = static_cast<int>(nD);
    return validateRequest(req, err);
}

// 解析整档扫描的起止档；支持 gear_start/gear_end、k_start/k_end、
// start_gear/end_gear、驼峰名以及 gear_range/range 二元数组或对象。
// 未出现任何范围字段时 sr.present=false（走原有单档路径）。
bool scanRangeFromJson(const JsonValue& root, const Request& base,
                       ScanRange& sr, std::string& err) {
    double ds = 0.0, de = 0.0;
    bool hs = false, he = false;
    if (!jsonNumberField(root,
            {"gear_start", "gearStart", "start_gear", "startGear",
             "k_start", "kStart", "start_k", "startK",
             "gear0", "k0", "gear_lo", "k_lo", "lo", "start"},
            ds, hs, err)) return false;
    if (!jsonNumberField(root,
            {"gear_end", "gearEnd", "end_gear", "endGear",
             "k_end", "kEnd", "end_k", "endK",
             "gear1", "k1", "gear_hi", "k_hi", "hi", "end"},
            de, he, err)) return false;

    static const char* kArrayKeys[] = {
        "gear_range", "gearRange", "k_range", "kRange",
        "scan_range", "scanRange", "gear_span", "gears", "range"};
    for (const char* key : kArrayKeys) {
        auto it = root.obj.find(key);
        if (it == root.obj.end()) continue;
        const JsonValue& v = it->second;
        double a = 0.0, b = 0.0;
        if (v.type == JsonValue::ARR && v.arr.size() == 2 &&
            v.arr[0].type == JsonValue::NUM && v.arr[1].type == JsonValue::NUM) {
            a = v.arr[0].number;
            b = v.arr[1].number;
        } else if (v.type == JsonValue::OBJ) {
            auto fs = v.obj.find("start");
            auto fe = v.obj.find("end");
            if (fs == v.obj.end() || fe == v.obj.end() ||
                fs->second.type != JsonValue::NUM || fe->second.type != JsonValue::NUM) {
                err = std::string("字段 ") + key + " 必须是 {\"start\":..,\"end\":..}";
                return false;
            }
            a = fs->second.number;
            b = fe->second.number;
        } else {
            err = std::string("字段 ") + key + " 必须是 [起始档, 结束档]";
            return false;
        }
        if (hs || he) { err = "起止档标量与范围数组不能同时指定"; return false; }
        ds = a; de = b; hs = he = true;
        break;
    }

    if (!hs && !he) { sr.present = false; return true; }
    sr.present = true;
    if (!hs) ds = static_cast<double>(base.gear);  // 只给止档时起档回退到 gear/0
    if (!he) de = 128.0;
    if (std::floor(ds) != ds || std::floor(de) != de) {
        err = "扫描起止档必须是整数（0～128，含首尾）"; return false;
    }
    const int s = static_cast<int>(ds);
    const int e = static_cast<int>(de);
    if (s < 0 || s > 128 || e < 0 || e > 128) {
        err = "扫描起止档必须在 0～128 之间"; return false;
    }
    if (s > e) {
        err = "起始档不能大于结束档"; return false;
    }
    sr.start = s;
    sr.end = e;
    return true;
}

// 从已解析的请求文本直接构造批量请求（供 main 与自测复用）
bool batchRequestFromJson(const std::string& text, BatchRequest& breq,
                          std::string& err) {
    Request base;
    if (!requestFromJson(text, base, err)) return false;
    JsonValue root;
    JsonParser parser(text);
    if (!parser.parse(root) || root.type != JsonValue::OBJ) {
        err = "请求体不是合法 JSON 对象：" + parser.error();
        return false;
    }
    ScanRange sr;
    if (!scanRangeFromJson(root, base, sr, err)) return false;
    if (!sr.present) { err = "请求未包含扫描起止档字段"; return false; }
    breq.r1 = base.r1;
    breq.r2 = base.r2;
    breq.samples = base.samples;
    breq.range = sr;
    return true;
}

// ---------------------------------------------------------------------------
// 迭代 radix-2 FFT（原地；invert=false 为正指数约定，true 为逆变换并除以 N）
// ---------------------------------------------------------------------------
void fftRadix2(std::vector<Complex>& a, bool invert) {
    const int n = static_cast<int>(a.size());
    for (int i = 1, j = 0; i < n; ++i) {
        int bit = n >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        const double ang = 2.0 * PI / static_cast<double>(len) * (invert ? -1.0 : 1.0);
        const Complex wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            Complex w(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                Complex u = a[i + j];
                Complex v = a[i + j + len / 2] * w;
                a[i + j] = u + v;
                a[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
    if (invert) {
        const double invN = 1.0 / static_cast<double>(n);
        for (Complex& x : a) x *= invN;
    }
}

long long peakRssKb() {
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) return static_cast<long long>(ru.ru_maxrss);
    return -1;
}

// 读取 /proc/self/status 的 VmHWM（exec 之后本求解器地址空间的峰值 RSS，
// 不受启动器 fork 瞬间继承父进程页表的高水位影响；Linux 专属）。
long long vmHwmKb() {
    FILE* f = std::fopen("/proc/self/status", "r");
    if (!f) return -1;
    char line[256];
    long long value = -1;
    while (std::fgets(line, static_cast<int>(sizeof(line)), f)) {
        if (std::strncmp(line, "VmHWM:", 6) == 0) {
            if (std::sscanf(line + 6, "%lld", &value) == 1) break;
        }
    }
    std::fclose(f);
    return value;
}

double relativePowerDrift(double p1, double parr) {
    double denom = std::max(std::abs(p1), 1e-300);
    return std::abs(parr - p1) / denom;
}

// 漂移守卫谓词（批量扫描逐档复用；非有限值同样判超限）
bool driftViolates(double drift) {
    return !std::isfinite(drift) || drift > kDriftLimit;
}

double gratingPower(const std::vector<unsigned char>& g) {
    double s = 0.0;
    for (unsigned char v : g) s += static_cast<double>(v);
    return s / static_cast<double>(g.size());
}

// 前片二进制场 -> 正指数 FFT -> Talbot 相位 -> 逆 FFT，返回后片平面 |E_z|^2。
// 单档路径使用与初版完全相同的逐桶 trig 相位表达式（运算顺序固定）。
std::vector<double> propagatePowerE2(const std::vector<unsigned char>& g1, int N, int gear) {
    std::vector<Complex> buf(N);
    for (int i = 0; i < N; ++i) buf[i] = Complex(static_cast<double>(g1[i]), 0.0);

    fftRadix2(buf, false);

    for (int m = 0; m < N; ++m) {
        // FFT 桶 m 对应的有符号谐波阶数（与正指数 FFT 约定配对；相位只含 m^2，
        // 符号方向不影响结果）
        int q = (m <= N / 2) ? m : (m - N);
        const double phaseArg = -2.0 * PI * static_cast<double>(gear)
                                * static_cast<double>(q * q) / 128.0;
        buf[m] *= Complex(std::cos(phaseArg), std::sin(phaseArg));
    }
    fftRadix2(buf, true);

    std::vector<double> e2(N);
    for (int i = 0; i < N; ++i) e2[i] = std::norm(buf[i]);
    return e2;
}

// 原始 64 横移相关（逐 i 循环、显式循环移位），单档 /api/solve 路径保持不变。
std::vector<double> curveNaive(const std::vector<double>& e2,
                               const std::vector<unsigned char>& g2,
                               int N, int S) {
    std::vector<double> curve(S, 0.0);
    for (int j = 0; j < S; ++j) {
        const int off = static_cast<int>(static_cast<long long>(j) * N / S);
        double power = 0.0;
        for (int i = 0; i < N; ++i) {
            int idx = i - off;
            if (idx < 0) idx += N;
            power += e2[i] * static_cast<double>(g2[idx]);
        }
        curve[j] = power / static_cast<double>(N);
    }
    return curve;
}

// ---------------------------------------------------------------------------
// 块折叠快速相关（整档扫描热路径）
//
// 64 个横移恰好是 M=N/64 个网格点的整数倍移位。把 N 个网格按 64 个块
// （每块 M 点）重排，令 i=b*M+t、off_j=j*M，则
//   T_j = (1/N) Σ_{b'} Σ_t e2[((b'+j) mod 64)*M + t] * g2[b'*M + t]
// 与 curveNaive 是完全相同的一组乘积项，仅求和顺序按块重排（双精度舍入
// 差异通常 ~1e-15，远小于任务要求的 1e-10）。
// g2 由左缘对齐矩形生成：每个块要么全 0、要么全 1、至多一个“前缀为 1”的
// 边缘块；这里对混合块保留其全部为 1 的 t 下标表，因此对任意 g2 都精确。
// ---------------------------------------------------------------------------
struct CorrPlan {
    int M = 1;
    std::vector<int> fullBlocks;                 // g2 整块全 1 的块号 b'
    struct MixedBlock { int block; std::vector<int> ts; };  // 块内 g2=1 的 t
    std::vector<MixedBlock> mixed;
};

CorrPlan buildCorrPlan(const std::vector<unsigned char>& g2, int N, int S) {
    CorrPlan plan;
    plan.M = N / S;
    const int M = plan.M;
    for (int b = 0; b < S; ++b) {
        int ones = 0;
        for (int t = 0; t < M; ++t) ones += g2[b * M + t];
        if (ones == 0) continue;
        if (ones == M) {
            plan.fullBlocks.push_back(b);
        } else {
            CorrPlan::MixedBlock mb;
            mb.block = b;
            mb.ts.reserve(ones);
            for (int t = 0; t < M; ++t)
                if (g2[b * M + t]) mb.ts.push_back(t);
            plan.mixed.push_back(std::move(mb));
        }
    }
    return plan;
}

std::vector<double> curveFast(const std::vector<double>& e2,
                              const CorrPlan& plan, int N, int S) {
    const int M = plan.M;
    std::vector<double> blockSum(S, 0.0);
    for (int b = 0; b < S; ++b) {
        double s = 0.0;
        const int base = b * M;
        for (int t = 0; t < M; ++t) s += e2[base + t];
        blockSum[b] = s;
    }
    std::vector<double> curve(S, 0.0);
    for (int j = 0; j < S; ++j) {
        double power = 0.0;
        for (int bp : plan.fullBlocks)
            power += blockSum[(bp + j) % S];
        for (const auto& mb : plan.mixed) {
            const int rb = (mb.block + j) % S;  // 旋转后的 e2 块号
            const int base = rb * M;
            for (int t : mb.ts) power += e2[base + t];
        }
        curve[j] = power / static_cast<double>(N);
    }
    return curve;
}

// 相位查找表：p_k[m] 只依赖 m^2 mod 128（k 为整数），预计算 129 档 × 128
// 个余数的复相位，避免整轮扫描中对每个网格桶重复调用 cos/sin（129*N 次
// 三角调用 -> 129*128 次）。
using PhaseTable = std::vector<std::vector<Complex>>;

PhaseTable buildPhaseTable() {
    PhaseTable tab(129, std::vector<Complex>(128, Complex(0.0, 0.0)));
    for (int k = 0; k <= 128; ++k) {
        for (int r = 0; r < 128; ++r) {
            const double a = -2.0 * PI * static_cast<double>(k)
                             * static_cast<double>(r) / 128.0;
            tab[k][r] = Complex(std::cos(a), std::sin(a));
        }
    }
    return tab;
}

// ---------------------------------------------------------------------------
// 核心求解（单档，/api/solve 原有请求/响应路径）
// ---------------------------------------------------------------------------
Result solveCore(const Request& req) {
    Result res;
    res.req = req;
    res.shifts.resize(kShiftCount);
    res.curve.assign(kShiftCount, 0.0);
    for (int j = 0; j < kShiftCount; ++j)
        res.shifts[j] = static_cast<double>(j) / static_cast<double>(kShiftCount);

    auto t0 = std::chrono::steady_clock::now();

    const int N = req.samples;
    const int S = kShiftCount;

    // 两片的周期二进制开口（网格点 x_i = i/N；零偏左缘在 x=0）
    std::vector<unsigned char> g1(N), g2(N);
    for (int i = 0; i < N; ++i) {
        const double x = static_cast<double>(i) / static_cast<double>(N);
        g1[i] = (x < req.r1) ? 1 : 0;
        g2[i] = (x < req.r2) ? 1 : 0;
    }

    const double p1 = gratingPower(g1);

    // 前片透过场传播到后片平面（与初版同一 FFT/相位/IFFT 序列）
    std::vector<double> e2 = propagatePowerE2(g1, N, req.gear);

    double parr = 0.0;
    for (double v : e2) parr += v;
    parr /= static_cast<double>(N);

    const double drift = relativePowerDrift(p1, parr);
    res.powerAfterGrating1 = p1;
    res.powerAtGrating2 = parr;
    res.powerDrift = drift;

    if (driftViolates(drift)) {
        res.ok = false;
        res.errorCode = "POWER_DRIFT";
        std::ostringstream os;
        os << "两片之间功率相对漂移 " << std::scientific << drift
           << " 超过阈值 " << kDriftLimit << "，求解结果不可信，已撤下曲线";
        res.errorMessage = os.str();
        auto t1 = std::chrono::steady_clock::now();
        res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        res.peakRssKb = peakRssKb();
        res.vmHwmKb = vmHwmKb();
        return res;
    }

    res.curve = curveNaive(e2, g2, N, S);

    // 所有全局最高点（数值并列容差内全部列出，按横移顺序）
    double maxT = -1.0;
    for (double v : res.curve) maxT = std::max(maxT, v);
    res.maxTransmission = maxT;

    const double tol = kPeakTol * std::max(1.0, maxT);
    for (int j = 0; j < S; ++j) {
        if (res.curve[j] >= maxT - tol) {
            Peak pk;
            pk.index = j;
            pk.shift = res.shifts[j];
            pk.transmission = res.curve[j];
            res.peaks.push_back(pk);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.peakRssKb = peakRssKb();
    res.vmHwmKb = vmHwmKb();
    return res;
}

// ---------------------------------------------------------------------------
// 整档扫描：一次进程扫完 [gearStart, gearEnd]（含首尾），
// 输出 64 个横移格各自在所选档内的最低功率，以及“最低功率中的最高格”
// （1e-11 容差保留并列）。任一档功率漂移超限则 ok=false/POWER_DRIFT，
// 带 drift_gears 超限档列表，且不含 min_curve / recommended（撤下）。
// ScanRange / BatchRequest 定义见前文“请求 / 结果”。
// ---------------------------------------------------------------------------
struct BatchResult {
    bool ok = true;
    std::string errorCode;
    std::string errorMessage;

    BatchRequest req;
    std::vector<double> shifts;       // 64
    std::vector<double> minCurve;     // 64：每格跨档最低功率
    std::vector<int> minGears;        // 64：首次取得该最低值的档（升序扫描）
    std::vector<Peak> recommended;    // 最高的最低功率格（容差并列）
    double bestMin = 0.0;
    int nGears = 0;

    double p1 = 0.0;
    double maxDrift = 0.0;
    std::vector<int> driftGears;

    double solveMs = 0.0;
    long long peakRssKb = 0;
    long long vmHwmKb = 0;
};

BatchResult solveBatch(const BatchRequest& breq) {
    BatchResult res;
    res.req = breq;
    const int S = kShiftCount;
    res.shifts.resize(S);
    for (int j = 0; j < S; ++j)
        res.shifts[j] = static_cast<double>(j) / static_cast<double>(S);

    auto t0 = std::chrono::steady_clock::now();

    const int N = breq.samples;
    const int ks = breq.range.start;
    const int ke = breq.range.end;
    res.nGears = ke - ks + 1;

    // 两片开口网格只建一次
    std::vector<unsigned char> g1(N), g2(N);
    for (int i = 0; i < N; ++i) {
        const double x = static_cast<double>(i) / static_cast<double>(N);
        g1[i] = (x < breq.r1) ? 1 : 0;
        g2[i] = (x < breq.r2) ? 1 : 0;
    }
    const double p1 = gratingPower(g1);
    res.p1 = p1;

    // 关键提速 1：前片 FFT 只做一次，所有档复用同一频谱 F1
    std::vector<Complex> f1(N);
    for (int i = 0; i < N; ++i) f1[i] = Complex(static_cast<double>(g1[i]), 0.0);
    fftRadix2(f1, false);

    // 关键提速 2：相位因子按 m^2 mod 128 查预计算表（无逐桶三角函数）
    const PhaseTable phaseTab = buildPhaseTable();

    // 关键提速 3：64 横移相关用块折叠精确重排（O(N + 64*边缘块) 量级）
    const CorrPlan plan = buildCorrPlan(g2, N, S);

    std::vector<double> minCurve(S, std::numeric_limits<double>::infinity());
    std::vector<int> minGears(S, -1);
    std::vector<Complex> buf(N);
    std::vector<double> e2(N);

    for (int k = ks; k <= ke; ++k) {
        buf = f1;  // 每档从同一份前片频谱出发
        const std::vector<Complex>& ph = phaseTab[k];
        for (int m = 0; m < N; ++m) {
            const int rm = m & 127;
            const int residue = (rm * rm) & 127;  // m^2 mod 128
            buf[m] *= ph[residue];
        }
        fftRadix2(buf, true);

        double parr = 0.0;
        for (int i = 0; i < N; ++i) {
            e2[i] = std::norm(buf[i]);
            parr += e2[i];
        }
        parr /= static_cast<double>(N);

        const double drift = relativePowerDrift(p1, parr);
        if (drift > res.maxDrift) res.maxDrift = drift;
        if (driftViolates(drift)) res.driftGears.push_back(k);

        // 该档 64 格功率（块折叠快速相关；与逐档 naive 同值）
        std::vector<double> curve = curveFast(e2, plan, N, S);
        for (int j = 0; j < S; ++j) {
            if (curve[j] < minCurve[j]) {
                minCurve[j] = curve[j];
                minGears[j] = k;  // 升序扫描，保留首次取得最小值的档
            }
        }
    }

    res.minCurve = std::move(minCurve);
    res.minGears = std::move(minGears);

    auto t1 = std::chrono::steady_clock::now();
    res.solveMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    res.peakRssKb = peakRssKb();
    res.vmHwmKb = vmHwmKb();

    // 漂移守卫：任一档超限 -> 结构化失败，报出全部超限档，撤下最低功率/推荐格
    if (!res.driftGears.empty() || !std::isfinite(res.maxDrift)) {
        res.ok = false;
        res.errorCode = "POWER_DRIFT";
        std::ostringstream os;
        os << "整档扫描 " << ks << "～" << ke << " 中有 " << res.driftGears.size()
           << " 个间距档两片间功率相对漂移超过阈值 " << kDriftLimit << "：档 k=[";
        for (size_t i = 0; i < res.driftGears.size(); ++i) {
            if (i) os << ", ";
            os << res.driftGears[i];
        }
        os << "]（最大相对漂移 " << std::scientific << res.maxDrift
           << "）；按约定已报出超限档并撤下 64 格最低功率与推荐格";
        res.errorMessage = os.str();
        return res;
    }

    // 推荐格：64 个最低功率中的最大值（maximin），1e-11 绝对容差保留并列
    double best = -1.0;
    for (double v : res.minCurve) best = std::max(best, v);
    res.bestMin = best;
    const double tol = kPeakTol * std::max(1.0, best);
    for (int j = 0; j < S; ++j) {
        if (res.minCurve[j] >= best - tol) {
            Peak pk;
            pk.index = j;
            pk.shift = res.shifts[j];
            pk.transmission = res.minCurve[j];
            res.recommended.push_back(pk);
        }
    }
    return res;
}

// ---------------------------------------------------------------------------
// JSON 输出
// ---------------------------------------------------------------------------
std::string renderResult(const Result& r) {
    std::ostringstream os;
    os << std::setprecision(17);
    os << "{\n";
    os << "  \"ok\": " << (r.ok ? "true" : "false") << ",\n";
    os << "  \"params\": {\"r1\": " << r.req.r1 << ", \"r2\": " << r.req.r2
       << ", \"gear\": " << r.req.gear << ", \"samples\": " << r.req.samples
       << ", \"shifts\": " << kShiftCount << "},\n";
    os << "  \"model\": {\"z_over_zT\": " << (static_cast<double>(r.req.gear) / 128.0)
       << ", \"talbot_distance\": \"zT=2*d^2/lambda\", \"convention\": \"s=delta/d, grating2 left edge at u=s\"},\n";

    if (!r.ok) {
        os << "  \"error\": {\"code\": \"" << jsonEscape(r.errorCode)
           << "\", \"message\": \"" << jsonEscape(r.errorMessage) << "\"},\n";
        os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
           << r.powerAfterGrating1 << ", \"arrival_grating2\": " << r.powerAtGrating2
           << ", \"relative_drift\": " << r.powerDrift << ", \"drift_limit\": "
           << kDriftLimit << "},\n";
        os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
        os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
       << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
        os << "}\n";
        return os.str();
    }

    os << "  \"shift_fractions\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.shifts[j];
    }
    os << "],\n  \"curve\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.curve[j];
    }
    os << "],\n";
    os << "  \"peaks\": [";
    for (size_t p = 0; p < r.peaks.size(); ++p) {
        if (p) os << ", ";
        const Peak& pk = r.peaks[p];
        os << "{\"index\": " << pk.index << ", \"shift_fraction\": " << pk.shift
           << ", \"transmission\": " << pk.transmission << "}";
    }
    os << "],\n";
    os << "  \"max_transmission\": " << r.maxTransmission << ",\n";
    os << "  \"n_peaks\": " << r.peaks.size() << ",\n";
    os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
       << r.powerAfterGrating1 << ", \"arrival_grating2\": " << r.powerAtGrating2
       << ", \"relative_drift\": " << r.powerDrift << ", \"drift_limit\": "
       << kDriftLimit << "},\n";
    os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
    os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
       << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
    os << "}\n";
    return os.str();
}

std::string renderErrorJson(const std::string& code, const std::string& message) {
    std::ostringstream os;
    os << "{\n  \"ok\": false,\n  \"error\": {\"code\": \"" << jsonEscape(code)
       << "\", \"message\": \"" << jsonEscape(message) << "\"}\n}\n";
    return os.str();
}

// ---------------------------------------------------------------------------
// 整档扫描结果 JSON
// ---------------------------------------------------------------------------
std::string renderBatchResult(const BatchResult& r) {
    std::ostringstream os;
    os << std::setprecision(17);
    os << "{\n";
    os << "  \"ok\": " << (r.ok ? "true" : "false") << ",\n";
    os << "  \"mode\": \"gear_scan\",\n";
    os << "  \"params\": {\"r1\": " << r.req.r1 << ", \"r2\": " << r.req.r2
       << ", \"samples\": " << r.req.samples
       << ", \"gear_start\": " << r.req.range.start
       << ", \"gear_end\": " << r.req.range.end
       << ", \"gears_scanned\": " << r.nGears
       << ", \"shifts\": " << kShiftCount << "},\n";
    os << "  \"scan\": {\"gear_start\": " << r.req.range.start
       << ", \"gear_end\": " << r.req.range.end
       << ", \"n_gears\": " << r.nGears
       << ", \"drift_limit\": " << kDriftLimit
       << ", \"max_relative_drift\": " << r.maxDrift
       << ", \"drift_gears\": [";
    for (size_t i = 0; i < r.driftGears.size(); ++i) {
        if (i) os << ", ";
        os << r.driftGears[i];
    }
    os << "]},\n";

    if (!r.ok) {
        os << "  \"error\": {\"code\": \"" << jsonEscape(r.errorCode)
           << "\", \"message\": \"" << jsonEscape(r.errorMessage) << "\"},\n";
        os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
           << r.p1 << ", \"relative_drift\": " << r.maxDrift
           << ", \"drift_limit\": " << kDriftLimit << "},\n";
        os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
        os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
           << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
        os << "}\n";
        return os.str();
    }

    os << "  \"shift_fractions\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.shifts[j];
    }
    os << "],\n";
    os << "  \"min_curve\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.minCurve[j];
    }
    os << "],\n";
    os << "  \"minimums\": [";  // 别名，便于不同调用方按名取值
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.minCurve[j];
    }
    os << "],\n";
    os << "  \"min_powers\": [";  // 另一常见命名别名
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.minCurve[j];
    }
    os << "],\n";
    os << "  \"min_gears\": [";
    for (int j = 0; j < kShiftCount; ++j) {
        if (j) os << ", ";
        os << r.minGears[j];
    }
    os << "],\n";
    os << "  \"recommended\": [";
    for (size_t p = 0; p < r.recommended.size(); ++p) {
        if (p) os << ", ";
        const Peak& pk = r.recommended[p];
        os << "{\"index\": " << pk.index << ", \"shift_fraction\": " << pk.shift
           << ", \"min_transmission\": " << pk.transmission
           << ", \"min_gear\": " << r.minGears[pk.index] << "}";
    }
    os << "],\n";
    os << "  \"best_min_transmission\": " << r.bestMin << ",\n";
    os << "  \"n_recommended\": " << r.recommended.size() << ",\n";
    os << "  \"power\": {\"incident_front\": 1.0, \"after_grating1\": "
       << r.p1 << ", \"relative_drift\": " << r.maxDrift
       << ", \"max_relative_drift\": " << r.maxDrift
       << ", \"drift_limit\": " << kDriftLimit << "},\n";
    os << "  \"optimization\": {\"shared_forward_fft\": true, "
          "\"phase_residue_table\": true, \"block_folded_correlation\": true, "
          "\"correlation_matches_naive\": true},\n";
    os << "  \"timing\": {\"solve_ms\": " << r.solveMs << "},\n";
    os << "  \"process\": {\"peak_rss_kb\": " << r.peakRssKb
       << ", \"vm_hwm_kb\": " << r.vmHwmKb << "}\n";
    os << "}\n";
    return os.str();
}

// ---------------------------------------------------------------------------
// 解析曲线参考（仅用于内置自检的零距 / 半距样例）：周期圆弧重叠长度
// ---------------------------------------------------------------------------
double arcOverlap(double startA, double lenA, double startB, double lenB) {
    auto pieces = [](double st, double ln) {
        st = std::fmod(st, 1.0);
        if (st < 0) st += 1.0;
        double end = st + ln;
        std::vector<std::pair<double, double>> out;
        if (end <= 1.0 + 1e-15) {
            out.emplace_back(st, end);
        } else {
            out.emplace_back(st, 1.0);
            out.emplace_back(0.0, end - 1.0);
        }
        return out;
    };
    double total = 0.0;
    for (auto [alo, ahi] : pieces(startA, lenA))
        for (auto [blo, bhi] : pieces(startB, lenB))
            total += std::max(0.0, std::min(ahi, bhi) - std::max(alo, blo));
    return total;
}

double analyticZeroOrHalf(double r1, double r2, int gear, double s) {
    double a0 = (gear == 64) ? 0.5 : 0.0;
    return arcOverlap(a0, r1, s, r2);
}

// ---------------------------------------------------------------------------
// 内置自检（--selftest）
// ---------------------------------------------------------------------------
int runSelfTest() {
    int checks = 0;
    int failures = 0;
    auto check = [&](bool cond, const std::string& name) {
        ++checks;
        if (cond) {
            std::cout << "  [PASS] " << name << "\n";
        } else {
            ++failures;
            std::cerr << "  [FAIL] " << name << "\n";
        }
    };

    std::cout << "== C++ solver built-in selftest ==\n";

    // 1) FFT 往返与 Parseval
    for (int N : {64, 128, 1024, 65536}) {
        std::vector<Complex> x(N), y(N);
        uint64_t seed = 0x123456789abcdef0ULL ^ static_cast<uint64_t>(N);
        auto lcg = [&]() {
            seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
            return static_cast<double>((seed >> 33) & 0xffffff) / 16777215.0;
        };
        double sumSq = 0;
        for (int i = 0; i < N; ++i) {
            double v = lcg();
            x[i] = Complex(v, 0.37 * lcg());
            y[i] = x[i];
            sumSq += std::norm(x[i]);
        }
        fftRadix2(y, false);
        double fftEnergy = 0;
        for (const Complex& c : y) fftEnergy += std::norm(c);
        fftRadix2(y, true);
        double maxErr = 0;
        for (int i = 0; i < N; ++i) maxErr = std::max(maxErr, std::abs(y[i] - x[i]));
        check(maxErr < 1e-9, "FFT roundtrip N=" + std::to_string(N) +
                               " maxErr=" + std::to_string(maxErr));
        check(std::abs(fftEnergy / N - sumSq) / std::max(1.0, sumSq) < 1e-10,
              "Parseval N=" + std::to_string(N));
    }

    // 2) 解析重叠公式的已知值
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 0, 0.0) - 0.22) < 1e-12,
          "analytic A T(0)=min(r1,r2)=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 0, 1.0 / 64.0) - 0.22) < 1e-12,
          "analytic A T(1/64) plateau=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 0, 2.0 / 64.0) - 0.20875) < 1e-12,
          "analytic A T(2/64)=0.20875");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 64, 0.5) - 0.22) < 1e-12,
          "analytic B T(0.5)=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 64, 33.0 / 64.0) - 0.22) < 1e-12,
          "analytic B T(33/64) plateau=0.22");
    check(std::abs(analyticZeroOrHalf(0.24, 0.22, 64, 34.0 / 64.0) - 0.20875) < 1e-12,
          "analytic B T(34/64)=0.20875");

    // 3) 漂移守卫逻辑（入参为功率绝对值，漂移按 |P_arr-P1|/P1 计算）
    check(relativePowerDrift(0.25, 0.25 * (1.0 + 5e-10)) < kDriftLimit,
          "drift guard accepts relative 5e-10");
    check(relativePowerDrift(0.25, 0.25 * (1.0 + 5e-9)) > kDriftLimit,
          "drift guard rejects relative 5e-9");

    // 4) 参数校验
    Request bad;
    std::string err;
    bad = Request{0.24, 0.22, 0, 64};
    check(validateRequest(bad, err), "valid baseline request");
    bad.r1 = 1.5; check(!validateRequest(bad, err), "reject r1>0.9");
    bad = Request{0.24, 0.22, 0, 64}; bad.r2 = 0.05;
    check(!validateRequest(bad, err), "reject r2<0.1");
    bad = Request{0.24, 0.22, 129, 64};
    check(!validateRequest(bad, err), "reject gear=129");
    bad = Request{0.24, 0.22, 0, 100};
    check(!validateRequest(bad, err), "reject N=100 (not power of two)");
    bad = Request{0.24, 0.22, 0, 32};
    check(!validateRequest(bad, err), "reject N=32 (<64)");
    bad = Request{0.24, 0.22, 0, 131072};
    check(!validateRequest(bad, err), "reject N=131072 (>65536)");

    // 5) 端到端样例 A：N=64，零距，峰位 j={0,1}，最大 15/64（点采样量化）
    {
        Request req{0.24, 0.22, 0, 64};
        Result r = solveCore(req);
        check(r.ok, "sample A solve ok (drift=" + std::to_string(r.powerDrift) + ")");
        check(r.powerDrift < kDriftLimit, "sample A drift < 1e-9");
        std::string pk;
        for (const auto& p : r.peaks) { pk += std::to_string(p.index) + ","; }
        check(r.peaks.size() == 2 && r.peaks[0].index == 0 && r.peaks[1].index == 1,
              "sample A peaks == {0,1} (got " + pk + ")");
        check(std::abs(r.maxTransmission - 15.0 / 64.0) < 1e-9,
              "sample A max == 15/64 quantized (got " + std::to_string(r.maxTransmission) + ")");
    }

    // 6) 端到端样例 B：N=64，半距，峰位 j={32,33}
    {
        Request req{0.24, 0.22, 64, 64};
        Result r = solveCore(req);
        check(r.ok, "sample B solve ok (drift=" + std::to_string(r.powerDrift) + ")");
        check(r.powerDrift < kDriftLimit, "sample B drift < 1e-9");
        std::string pk;
        for (const auto& p : r.peaks) { pk += std::to_string(p.index) + ","; }
        check(r.peaks.size() == 2 && r.peaks[0].index == 32 && r.peaks[1].index == 33,
              "sample B peaks == {32,33} (got " + pk + ")");
        check(std::abs(r.maxTransmission - 15.0 / 64.0) < 1e-9,
              "sample B max == 15/64 quantized (got " + std::to_string(r.maxTransmission) + ")");
    }

    // 7) 端到端样例 C：0.25/0.25，四分之一距，N=65536，峰位 j={0,32}，Tmax≈1/8
    {
        Request req{0.25, 0.25, 32, 65536};
        Result r = solveCore(req);
        check(r.ok, "sample C solve ok (drift=" + std::to_string(r.powerDrift) + ")");
        check(r.powerDrift < kDriftLimit, "sample C drift < 1e-9");
        std::string pk;
        for (const auto& p : r.peaks) { pk += std::to_string(p.index) + ","; }
        check(r.peaks.size() == 2 && r.peaks[0].index == 0 && r.peaks[1].index == 32,
              "sample C peaks == {0,32} (got " + pk + ")");
        check(std::abs(r.maxTransmission - 0.125) < 1e-8,
              "sample C max == 1/8 (got " + std::to_string(r.maxTransmission) + ")");
        std::cout << "  [INFO] sample C solve_ms=" << r.solveMs
                  << " rusage_maxrss_kb=" << r.peakRssKb
                  << " vmhwm_kb=" << r.vmHwmKb << "\n";
    }

    // 8) 块折叠快速相关与朴素 64 移位相关逐项一致（任务参数 0.6/0.45, N=65536）
    {
        const int N = 65536, S = kShiftCount;
        std::vector<unsigned char> g1(N), g2(N);
        for (int i = 0; i < N; ++i) {
            const double x = static_cast<double>(i) / static_cast<double>(N);
            g1[i] = (x < 0.6) ? 1 : 0;
            g2[i] = (x < 0.45) ? 1 : 0;
        }
        const CorrPlan plan = buildCorrPlan(g2, N, S);
        double worst = 0.0;
        for (int gear : {0, 1, 32, 64, 128}) {
            std::vector<double> e2 = propagatePowerE2(g1, N, gear);
            std::vector<double> a = curveNaive(e2, g2, N, S);
            std::vector<double> b = curveFast(e2, plan, N, S);
            for (int j = 0; j < S; ++j)
                worst = std::max(worst, std::abs(a[j] - b[j]));
        }
        check(worst < 1e-12,
              "folded correlation == naive at N=65536 r=0.6/0.45 worstDiff=" +
              std::to_string(worst));
    }

    // 8b) 不同开口比 / 采样数（含 M=1 的 N=64）块计划同样精确
    {
        const std::pair<double, int> cases[] = {
            {0.13, 1024}, {0.87, 2048}, {0.45, 64}, {0.6, 128}};
        for (const auto& cs : cases) {
            const double rr = cs.first;
            const int NN = cs.second;
            std::vector<unsigned char> g1(NN), g2(NN);
            for (int i = 0; i < NN; ++i) {
                const double x = static_cast<double>(i) / static_cast<double>(NN);
                g1[i] = (x < 0.6) ? 1 : 0;
                g2[i] = (x < rr) ? 1 : 0;
            }
            const CorrPlan plan = buildCorrPlan(g2, NN, kShiftCount);
            std::vector<double> e2 = propagatePowerE2(g1, NN, 37);
            std::vector<double> a = curveNaive(e2, g2, NN, kShiftCount);
            std::vector<double> b = curveFast(e2, plan, NN, kShiftCount);
            double w = 0.0;
            for (int j = 0; j < kShiftCount; ++j) w = std::max(w, std::abs(a[j] - b[j]));
            check(w < 1e-12, "folded==naive r2=" + std::to_string(rr) +
                             " N=" + std::to_string(NN) + " worst=" + std::to_string(w));
        }
    }

    // 8c) 批量漂移守卫谓词（含非有限值）
    check(!driftViolates(5e-10), "batch drift predicate accepts relative 5e-10");
    check(driftViolates(5e-9), "batch drift predicate rejects relative 5e-9");
    check(driftViolates(std::numeric_limits<double>::quiet_NaN()),
          "batch drift predicate rejects NaN");

    // 8d) 批量扫描 N=256 全 0～128：最低值/推荐格与 129 次朴素单档逐档参考一致
    {
        BatchRequest br;
        br.r1 = 0.6; br.r2 = 0.45; br.samples = 256;
        br.range = ScanRange{0, 128, true};
        BatchResult brs = solveBatch(br);
        check(brs.ok, "batch N=256 0..128 ok (maxDrift=" + std::to_string(brs.maxDrift) + ")");
        check(brs.driftGears.empty(), "batch N=256 reports no drift gears");
        check(brs.nGears == 129, "batch N=256 scans 129 gears");

        std::vector<double> refMin(kShiftCount, std::numeric_limits<double>::infinity());
        for (int k = 0; k <= 128; ++k) {
            Request rq{0.6, 0.45, k, 256};
            Result rs = solveCore(rq);
            if (!rs.ok) { check(false, "brute reference k=" + std::to_string(k) + " ok"); break; }
            for (int j = 0; j < kShiftCount; ++j) refMin[j] = std::min(refMin[j], rs.curve[j]);
        }
        double w = 0.0;
        for (int j = 0; j < kShiftCount; ++j)
            w = std::max(w, std::abs(brs.minCurve[j] - refMin[j]));
        check(w < 1e-12, "batch minima == 129 naive per-gear minima N=256 worstDiff=" +
                         std::to_string(w));

        double best = -1.0;
        for (double v : refMin) best = std::max(best, v);
        std::vector<int> refRec;
        for (int j = 0; j < kShiftCount; ++j)
            if (refMin[j] >= best - kPeakTol * std::max(1.0, best)) refRec.push_back(j);
        std::vector<int> gotRec;
        for (const auto& p : brs.recommended) gotRec.push_back(p.index);
        check(gotRec == refRec, "batch recommended tie set == brute-force set");

        // 子范围 10～20（含首尾，11 档）
        BatchRequest sub;
        sub.r1 = 0.6; sub.r2 = 0.45; sub.samples = 256;
        sub.range = ScanRange{10, 20, true};
        BatchResult subs = solveBatch(sub);
        std::vector<double> subRef(kShiftCount, std::numeric_limits<double>::infinity());
        for (int k = 10; k <= 20; ++k) {
            Result rs = solveCore(Request{0.6, 0.45, k, 256});
            for (int j = 0; j < kShiftCount; ++j) subRef[j] = std::min(subRef[j], rs.curve[j]);
        }
        double sw = 0.0;
        for (int j = 0; j < kShiftCount; ++j) sw = std::max(sw, std::abs(subs.minCurve[j] - subRef[j]));
        check(subs.ok && subs.nGears == 11 && sw < 1e-12,
              "batch subrange 10..20 (11 gears) matches brute force worst=" + std::to_string(sw));
    }

    // 8e) 任务规定参数：0.6/0.45、N=65536、0～128 整轮；推荐格应为对称并列 {21,53}
    {
        BatchRequest br;
        br.r1 = 0.6; br.r2 = 0.45; br.samples = 65536;
        br.range = ScanRange{0, 128, true};
        BatchResult brs = solveBatch(br);
        {
            std::ostringstream dos;
            dos << "TASK batch 0.6/0.45 N=65536 0..128 ok (maxDrift="
                << std::scientific << brs.maxDrift << ")";
            check(brs.ok, dos.str());
        }
        check(brs.driftGears.empty(), "TASK batch no drift gears");
        std::string rec;
        for (const auto& p : brs.recommended) { rec += std::to_string(p.index); rec += ","; }
        check(brs.recommended.size() == 2 &&
              brs.recommended[0].index == 21 && brs.recommended[1].index == 53,
              "TASK batch recommended == {21,53} (got " + rec + ")");
        check(std::abs(brs.bestMin - 0.2330945773273) < 1e-10,
              "TASK batch best min ≈ 0.2330945773 (got " +
              std::to_string(brs.bestMin) + ")");
        std::cout << "  [INFO] TASK batch solve_ms=" << brs.solveMs
                  << " rusage_maxrss_kb=" << brs.peakRssKb
                  << " vmhwm_kb=" << brs.vmHwmKb
                  << " max_drift=" << std::scientific << brs.maxDrift << "\n";
    }

    std::cout << "== selftest: " << checks - failures << "/" << checks
              << " checks passed ==\n";
    return failures == 0 ? 0 : 1;
}

}  // namespace dg

int main(int argc, char** argv) {
    using namespace dg;
    if (argc >= 2 && (std::strcmp(argv[1], "--selftest") == 0)) {
        return runSelfTest();
    }
    if (argc >= 2 && (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0)) {
        std::cout << "double-grating solver\n"
                     "  (no args)          read JSON request from stdin, write JSON result\n"
                     "                     single gear: {\"r1\",\"r2\",\"gear\",\"samples\"}\n"
                     "                     gear scan:   add \"gear_start\":0,\"gear_end\":128\n"
                     "  --selftest         run built-in numerical checks\n"
                     "  --help             this message\n";
        return 0;
    }

    std::string input((std::istreambuf_iterator<char>(std::cin)),
                      std::istreambuf_iterator<char>());

    JsonValue root;
    JsonParser rootParser(input);
    if (!rootParser.parse(root) || root.type != JsonValue::OBJ) {
        std::cout << renderErrorJson("INVALID_REQUEST",
                                     "请求体不是合法 JSON 对象：" + rootParser.error());
        return 0;
    }

    Request req;
    std::string err;
    if (!requestFromJson(input, req, err)) {
        std::cout << renderErrorJson("INVALID_REQUEST", err);
        return 0;
    }

    ScanRange range;
    if (!scanRangeFromJson(root, req, range, err)) {
        std::cout << renderErrorJson("INVALID_REQUEST", err);
        return 0;
    }

    if (range.present) {
        BatchRequest breq;
        breq.r1 = req.r1;
        breq.r2 = req.r2;
        breq.samples = req.samples;
        breq.range = range;
        BatchResult res = solveBatch(breq);
        std::cout << renderBatchResult(res);
        return 0;  // 结构化错误也以 0 退出，由 JSON 的 ok 字段表达
    }

    Result res = solveCore(req);
    std::cout << renderResult(res);
    return res.ok ? 0 : 0;  // 结构化错误也以 0 退出，由 JSON 的 ok 字段表达
}
