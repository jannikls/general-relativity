#pragma once
#include <set>
#include <string>

// This is the input schema, independent of all determinant and rank results.
inline bool valid_case(const std::string& name, int n, int m, int step, int d) {
    static std::set<std::string> seen;
    if (d<4 || d>7 || n!=d*(d-1)/2 || m<1 || m>n+1 ||
        name.substr(0,2)!=std::to_string(d)+"_" || !seen.insert(name).second)
        return false;
    const auto tag=name.substr(2);
    if (tag=="one_rest" || tag=="one_tilt" || tag=="rank_two" ||
        (d>=5 && (tag=="two_rest" || tag=="two_tilt"))) return step==1;
    if (step!=2 || d<5) return false;
    if (tag=="GR" || tag=="EGB" || tag=="EH_X6" || tag=="EGB_X6" ||
        tag=="Z_one" || tag=="Z_two" || tag=="Z_many") return true;
    return d==5 && (tag=="Z_equal_rest" || tag=="Z_equal_tilt" ||
        tag=="vvG_rest" || tag=="vvG_tilt" || tag=="U_G_rest" || tag=="U_G_tilt");
}
