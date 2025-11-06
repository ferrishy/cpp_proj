#ifndef PRACTICEKILL_FLATBUSH_H
#define PRACTICEKILL_FLATBUSH_H

#include <cstdint>
#include <vector>

inline uint32_t HilbertXYZToIndex(uint32_t n, uint32_t x, uint32_t y, uint32_t z);

template<typename TCoord>
class FlatBush {
public:
    struct Box {
        size_t index;
        TCoord min_x;
        TCoord min_y;
        TCoord min_z;
        TCoord max_x;
        TCoord max_y;
        TCoord max_z;
    };
    size_t node_size = 16;

    FlatBush();

    void Reserve(size_t size);

    size_t Add(TCoord min_x, TCoord min_y, TCoord min_z, TCoord max_x, TCoord max_y, TCoord max_z);

    void Finish();

    void Search(TCoord min_x, TCoord min_y, TCoord min_z, TCoord max_x, TCoord max_y, TCoord max_z,
                std::vector<size_t> &results) const;

    std::vector<size_t>
    Search(TCoord min_x, TCoord min_y, TCoord min_z, TCoord max_x, TCoord max_y, TCoord max_z) const;

private:
    std::vector<Box> boxes;
    Box bounds;
    std::vector<uint32_t> hilbert_values;
    std::vector<size_t> level_bounds;
    size_t num_items = 0;

    static Box InvertedBox();

    static void Sort(uint32_t *hilbertValues, Box *boxes, size_t left, size_t right);

};

// custom quicksort that sorts bbox data alongside the hilbert values
template<typename TCoord>
void FlatBush<TCoord>::Sort(uint32_t *values, Box *boxes, size_t left, size_t right) {
    if (left >= right)
        return;

    uint32_t pivot = values[(left + right) >> 1];
    size_t i = left - 1;
    size_t j = right + 1;

    while (true) {
        do
            i++;
        while (values[i] < pivot);
        do
            j--;
        while (values[j] > pivot);
        if (i >= j)
            break;
        std::swap(values[i], values[j]);
        std::swap(boxes[i], boxes[j]);
    }

    Sort(values, boxes, left, j);
    Sort(values, boxes, j + 1, right);
}

template<typename TCoord>
FlatBush<TCoord>::FlatBush() {
    bounds = InvertedBox();
}

template<typename TCoord>
void FlatBush<TCoord>::Reserve(size_t size) {
    size_t n = size;
    size_t num_nodes = n;
    do {
        n = (n + node_size - 1) / node_size;
        num_nodes += n;
    } while (n > 1);

    boxes.reserve(num_nodes);
}

template<typename TCoord>
size_t FlatBush<TCoord>::Add(TCoord min_x, TCoord min_y, TCoord min_z, TCoord max_x, TCoord max_y, TCoord max_z) {
    size_t index = boxes.size();
    boxes.push_back({index, min_x, min_y, min_z, max_x, max_y, max_z});
    bounds.min_x = std::min(bounds.min_x, min_x);
    bounds.min_y = std::min(bounds.min_y, min_y);
    bounds.min_z = std::min(bounds.min_z, min_z);
    bounds.max_x = std::max(bounds.max_x, max_x);
    bounds.max_y = std::max(bounds.max_y, max_y);
    bounds.max_z = std::max(bounds.max_z, max_z);
    return index;
}

template<typename TCoord>
void FlatBush<TCoord>::Finish() {
    if (node_size < 2)
        node_size = 2;

    num_items = boxes.size();

    // calculate the total number of nodes in the R-tree to allocate space for
    // and the index of each tree level (used in search later)
    size_t n = num_items;
    size_t numNodes = n;
    level_bounds.push_back(n);
    do {
        n = (n + node_size - 1) / node_size;
        numNodes += n;
        level_bounds.push_back(numNodes);
    } while (n > 1);
    TCoord length = bounds.max_x - bounds.min_x;
    TCoord width = bounds.max_y - bounds.min_y;
    TCoord height = bounds.max_z - bounds.min_z;
    hilbert_values.resize(boxes.size());
    TCoord hilbert_max = TCoord((1 << 16) - 1);

    // map item centers into Hilbert coordinate space and calculate Hilbert values
    for (size_t i = 0; i < boxes.size(); i++) {
        const auto &b = boxes[i];
        uint32_t x = uint32_t(hilbert_max * ((b.min_x + b.max_x) / 2 - bounds.min_x) / length);
        uint32_t y = uint32_t(hilbert_max * ((b.min_y + b.max_y) / 2 - bounds.min_y) / width);
        uint32_t z = uint32_t(hilbert_max * ((b.min_z + b.max_z) / 2 - bounds.min_z) / height);
        hilbert_values[i] = HilbertXYZToIndex(16, x, y, z);
    }

    // sort items by their Hilbert value (for packing later)
    if (!boxes.empty())
        Sort(&hilbert_values[0], &boxes[0], 0, boxes.size() - 1);

    // generate nodes at each tree level, bottom-up
    for (size_t i = 0, pos = 0; i < level_bounds.size() - 1; i++) {
        size_t end = level_bounds[i];

        // generate a parent node for each block of consecutive <nodeSize> nodes
        while (pos < end) {
            Box node_box = InvertedBox();
            node_box.index = pos;

            // calculate bbox for the new node
            for (size_t j = 0; j < node_size && pos < end; j++) {
                const auto &box = boxes[pos++];
                node_box.min_x = std::min(node_box.min_x, box.min_x);
                node_box.min_y = std::min(node_box.min_y, box.min_y);
                node_box.min_z = std::min(node_box.min_z, box.min_z);
                node_box.max_x = std::max(node_box.max_x, box.max_x);
                node_box.max_y = std::max(node_box.max_y, box.max_y);
                node_box.max_z = std::max(node_box.max_z, box.max_z);
            }

            // add the new node to the tree data
            boxes.push_back(node_box);
        }
    }
}

template<typename TCoord>
typename FlatBush<TCoord>::Box FlatBush<TCoord>::InvertedBox() {
    FlatBush<TCoord>::Box b;
    b.index = -1;
    b.min_x = std::numeric_limits<TCoord>::max();
    b.min_y = std::numeric_limits<TCoord>::max();
    b.min_z = std::numeric_limits<TCoord>::max();
    b.max_x = std::numeric_limits<TCoord>::lowest();
    b.max_y = std::numeric_limits<TCoord>::lowest();
    b.max_z = std::numeric_limits<TCoord>::lowest();
    return b;
}

inline uint32_t HilbertXYZToIndex(uint32_t n, uint32_t x, uint32_t y, uint32_t z) {
    // n: bits
    uint32_t m = 1 << (n - 1);
    uint32_t q = m;
    uint32_t p;

    while (q > 1) {
        p = q - 1;
        // x
        if (x & q) {
            x ^= p;
        } else {
            x ^= 0;
        }
        // y
        if (y & q) {
            x ^= p;
        } else {
            uint32_t u = (x ^ y) & p;
            x ^= u;
            y ^= u;
        }
        // z
        if (z & q) {
            x ^= p;
        } else {
            uint32_t u = (x ^ z) & p;
            x ^= u;
            z ^= u;
        }
        q >>= 1;
    }
    // Gray encode (inverse of decode)
    y ^= x;
    z ^= y;
    // final xor mask t(Skilling)
    uint32_t t = 0;
    q = m;
    while (q > 1) {
        if (z & q) {
            t ^= q - 1;
        }
        q >>= 1;
    }
    x ^= t;
    y ^= t;
    z ^= t;

    //
    uint32_t h = 0;
    for (int i = 0; i < n; i++) {
        h |= ((x >> i) & 1) << (i * 3 + 2);
        h |= ((y >> i) & 1) << (i * 3 + 1);
        h |= ((z >> i) & 1) << (i * 3 + 0);
    }
    return h;
}

template<typename TCoord>
std::vector<size_t>
FlatBush<TCoord>::Search(TCoord min_x, TCoord min_y, TCoord min_z, TCoord max_x, TCoord max_y, TCoord max_z) const {
    std::vector<size_t> results;
    Search(min_x, min_y, min_z, max_x, max_y, max_z, results);
    return results;
}

template<typename TCoord>
void FlatBush<TCoord>::Search(TCoord min_x, TCoord min_y, TCoord min_z, TCoord max_x, TCoord max_y, TCoord max_z,
                              std::vector<size_t> &results) const {
    if (level_bounds.empty()) {
        // Must call Finish()
        return;
    }
    std::vector<size_t> queue;
    queue.push_back(boxes.size() - 1);       // nodeIndex
    queue.push_back(level_bounds.size() - 1); // level

    while (!queue.empty()) {
        size_t nodeIndex = queue[queue.size() - 2];
        size_t level = queue[queue.size() - 1];
        queue.pop_back();
        queue.pop_back();

        // find the end index of the node
        size_t end = std::min(nodeIndex + node_size, level_bounds[level]);

        // search through child nodes
        for (size_t pos = nodeIndex; pos < end; pos++) {
            // check if node bbox intersects with query bbox
            if (max_x < boxes[pos].min_x ||
                max_y < boxes[pos].min_y ||
                max_z < boxes[pos].min_z ||
                min_x > boxes[pos].max_x ||
                min_y > boxes[pos].max_y ||
                min_z > boxes[pos].max_z) {
                continue;
            }
            if (nodeIndex < num_items) {
                // leaf item
                results.push_back(boxes[pos].index);
            } else {
                // node; add it to the search queue
                queue.push_back(boxes[pos].index);
                queue.push_back(level - 1);
            }
        }
    }
}

#endif //PRACTICEKILL_FLATBUSH_H
