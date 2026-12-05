// Validation only: asks the installed GNU C++ library for its actual ordering.
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#ifndef __GLIBCXX__
#error This probe requires GNU libstdc++ (the named compatibility profile).
#endif

struct Candidate { float score; int rc; std::size_t id; };

int main(int argc, char **argv) {
    const bool heap = argc > 1 && std::string(argv[1]) == "heap";
    const auto before = [](const Candidate &a, const Candidate &b) {
        return a.score > b.score || (a.score == b.score && a.rc > b.rc);
    };
    std::cerr << "__GLIBCXX__=" << __GLIBCXX__ << '\n';
    std::size_t n;
    while (std::cin >> n) {
        std::vector<Candidate> items(n);
        for (std::size_t i = 0; i < n; ++i) {
            if (!(std::cin >> items[i].score >> items[i].rc)) return 2;
            items[i].id = i;
        }
        if (heap) {
            std::make_heap(items.begin(), items.end(), before);
            std::sort_heap(items.begin(), items.end(), before);
        } else {
            std::sort(items.begin(), items.end(), before);
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (i) std::cout << ' ';
            std::cout << items[i].id;
        }
        std::cout << '\n';
    }
}
