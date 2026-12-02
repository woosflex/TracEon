#include <TracEon.h>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: " << argv[0] << " <input.fasta|fastq[.gz]> [cache.traceon]\n";
        return 2;
    }

    const std::string input_path = argv[1];
    const std::string cache_path = (argc >= 3) ? argv[2] : "dataset.traceon";

    // 1. Parse and validate input into a local snapshot, then persist as a mapped v5 cache.
    {
        TracEon::Cache builder;
        builder.loadFile(input_path);
        std::cout << "Loaded " << builder.size() << " records\n";
        builder.save(cache_path, TracEon::CacheStorage::Mapped);
    }

    // 2. Restore in a fresh Cache instance (validates CRC32C and builds a private index).
    TracEon::Cache reader;
    reader.restore(cache_path);

    // 3. Query by identifier. Borrowed views are valid only while this snapshot remains live.
    const auto keys = reader.getAllKeys();
    if (!keys.empty()) {
        const std::string& id = keys.front();
        if (reader.hasSequence(id)) {
            std::string_view seq = reader.getView(id);
            std::cout << "First record: " << id << " (" << seq.size() << " bases)\n";
        }
        if (auto rec = reader.getFastqRecord(id); rec && !rec->quality.empty()) {
            std::cout << "Quality length: " << rec->quality.size() << '\n';
        }
    }

    return 0;
}
