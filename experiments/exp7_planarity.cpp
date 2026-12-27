// Independent decision oracle on the underlying simple undirected host.
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/boyer_myrvold_planar_test.hpp>
#include <boost/version.hpp>
#include <iostream>
#include <string_view>
int main(int argc, char** argv) {
    if (argc==2 && std::string_view(argv[1])=="--version") {
        std::cout << BOOST_LIB_VERSION << '\n';
        return 0;
    }
    using Graph=boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS>;
    int n,m;
    while (std::cin >> n >> m) {
        if (n<1 || m<0) return 2;
        Graph graph(n);
        for (int i=0; i<m; ++i) {
            int u,v;
            if (!(std::cin>>u>>v) || u<0 || v<0 || u>=n || v>=n || u==v) return 2;
            boost::add_edge(u,v,graph);
        }
        std::cout << (boost::boyer_myrvold_planarity_test(graph) ? 1 : 0) << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
