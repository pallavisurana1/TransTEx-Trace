#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 4) return 1;
    std::ifstream selection(argv[1]);
    std::ofstream male(argv[2], std::ios::binary);
    std::ofstream female(argv[3], std::ios::binary);
    if (!selection || !male || !female) return 2;
    std::vector<char> groups;
    char group;
    while (selection >> group) groups.push_back(group);
    std::ios::sync_with_stdio(false);
    std::string line, male_row, female_row;
    size_t rows = 0;
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        male_row.clear();
        female_row.clear();
        size_t start = 0, column = 0;
        do {
            size_t end = line.find('\t', start);
            if (column >= groups.size()) return 3;
            group = groups[column++];
            if (group == 'b' || group == 'm') {
                if (column > 1) male_row += ',';
                male_row.append(line, start, end - start);
            }
            if (group == 'b' || group == 'f') {
                if (column > 1) female_row += ',';
                female_row.append(line, start, end - start);
            }
            if (end == std::string::npos) break;
            start = end + 1;
        } while (true);
        if (column != groups.size()) {
            std::cerr << "Unexpected column count in input line " << rows + 1 << '\n';
            return 4;
        }
        male << male_row << '\n';
        female << female_row << '\n';
        if (++rows % 25000 == 0) std::cerr << rows - 1 << " transcript rows streamed\n";
    }
    male.close();
    female.close();
    if (std::cin.bad() || !male || !female || rows < 2) return 5;
    std::cerr << rows - 1 << " transcript rows written per file\n";
}
