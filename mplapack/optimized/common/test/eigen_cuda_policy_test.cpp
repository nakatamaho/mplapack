#include "../eigen_cuda_policy.h"
#include "../cuda_host_memory.h"
#include <string>
#include <cstdio>
#include <initializer_list>
#include <condition_variable>
#include <thread>
#ifdef __linux__
#include <filesystem>
#endif

#define CHECK(expr) do { if (!(expr)) { std::fprintf(stderr, "line %d: %s\n", __LINE__, #expr); return 1; } } while (0)

int main() {
    using namespace mplapack_eigen_cuda;
    const auto available = parse_memavailable("MemFree: 2 kB\nMemAvailable:\t 147 kB\nCached: 90 kB\n");
    CHECK(available == 147 * 1024);
    CHECK(parse_memavailable("MemAvailable: 0 kB") == 0);
    for (auto bad : {"", "MemFree: 99 kB\nNotMemAvailable: 45 kB", "MemAvailable: kB",
                     "MemAvailable: -1 kB", "MemAvailable: 1.2 kB", "MemAvailable: 1 MB",
                     "MemAvailable: 1", "MemAvailable: 1kB", "MemAvailable: 1,024 kB",
                     "MemAvailable: 1 kB junk", "MemAvailable: 184467440737095516160 kB"})
        CHECK(!parse_memavailable(bad));
    CHECK(!parse_memavailable("MemAvailable: " + std::to_string(SIZE_MAX / 1024 + 1) + " kB"));
    CHECK(host_fits(147 * 512, 100000, available));
    CHECK(!host_fits(147 * 512 + 1, 100000, available));
    CHECK(!host_fits(100, 100, 199));
    CHECK(!host_fits(1, 100, 0));
    CHECK(!host_fits(101, 100, 1000));
    CHECK(host_fits(100, 100, std::nullopt));
    CHECK(!host_fits(101, 100, std::nullopt));

    CHECK(free_page_bytes(0, 4096) == 0);
    CHECK(!free_page_bytes(-1, 4096));
    CHECK(!free_page_bytes(1, 0));
#ifdef __linux__
    namespace fs = std::filesystem;
    char tmp[] = "policy-XXXXXX";
    CHECK(mkdtemp(tmp));
    const fs::path proc(tmp), root = proc / "cg test", child = root / "job";
    const auto mount = proc.string() + "/cg\\040test";
    fs::create_directories(child);
    std::ofstream(proc / "cgroup") << "0::/slice/job\n";
    std::ofstream(proc / "mountinfo") << "1 2 0:3 /slice " << mount << " rw shared:1 - cgroup2 none rw\n";
    auto live = [&] { return clamp_cgroups(200, proc.string()); };
    std::ofstream(child / "memory.max") << "max\n";
    CHECK(live() == 200);
    std::ofstream(root / "memory.max") << "300\n";
    std::ofstream(root / "memory.current") << "210\n";
    CHECK(live() == 90);
    std::ofstream(child / "memory.max") << "100\n";
    CHECK(live() == 90); // missing usage
    std::ofstream(child / "memory.current") << "105\n";
    CHECK(live() == 0);
    std::ofstream(child / "memory.stat") << "file 80\ninactive_file 25\n";
    CHECK(live() == 20);
    CHECK(clamp_cgroups(10, proc.string()) == 10);
    std::ofstream(proc / "cgroup") << "0::/\n4:cpu,memory:/job\n";
    std::ofstream(proc / "mountinfo") << "1 2 0:3 / " << mount << " rw - cgroup none rw,cpu,memory\n";
    std::ofstream(child / "memory.limit_in_bytes") << "9223372036854771712\n";
    std::ofstream(child / "memory.usage_in_bytes") << "50\n";
    CHECK(!clamp_cgroups({}, proc.string()));
    std::ofstream(root / "memory.limit_in_bytes") << "130\n";
    std::ofstream(root / "memory.usage_in_bytes") << "60\n";
    CHECK(live() == 70);
    std::ofstream(child / "memory.limit_in_bytes") << "50\n";
    CHECK(live() == 0);
    std::ofstream(proc / "mountinfo").close();
    CHECK(!live()); // No mount for the memory controller.
    std::ofstream(proc / "cgroup") << "4:cpu:/job\n";
    CHECK(live() == 200);

    const auto cg = proc / "cg";
    fs::create_directories(cg / "sub");
    std::ofstream(cg / "sub/memory.max") << "600\n";
    std::ofstream(cg / "sub/memory.current") << "400\n";
    std::ofstream(proc / "cgroup") << "0::/\n";
    std::ofstream(proc / "mountinfo") << "1 2 0:3 /.. " << cg.string() << " rw - cgroup2 none rw\n";
    CHECK(!clamp_cgroups(15000, proc.string()));

    std::ofstream(proc / "cgroup") << "0::/sub\n";
    const auto ordinary = "1 2 0:3 / " + cg.string() + " rw - cgroup2 none rw\n";
    const auto unrelated = "3 2 0:3 /other " + mount + " rw - cgroup2 none rw\n";
    std::ofstream(proc / "mountinfo") << ordinary << unrelated;
    CHECK(clamp_cgroups(15000, proc.string()) == 200);
    std::ofstream(proc / "mountinfo") << unrelated << ordinary;
    CHECK(clamp_cgroups(15000, proc.string()) == 200);
    std::ofstream(proc / "mountinfo") << unrelated;
    CHECK(!clamp_cgroups(15000, proc.string()));
    fs::remove_all(proc);
#endif

    HostBudget budget;
    auto take = [&](size_t need, std::optional<size_t> live, size_t limit = SIZE_MAX) {
        return budget.reserve(need, 30, limit, [=] { return live; });
    };
    CHECK(!take(1, 0));
    CHECK(!take(31, std::nullopt));
    CHECK(take(20, std::nullopt));
    CHECK(!take(11, std::nullopt));
    CHECK(take(10, std::nullopt));
    budget.release(30);
    CHECK(!take(60, 200, 59));
    CHECK(take(60, 200, 60)); // above fallback, local limit inclusive
    CHECK(!take(60, 200));    // first reservation not yet faulted in
    CHECK(!take(40, 140));    // external pressure before first reservation faults in
    CHECK(!take(10, 139));
    CHECK(!take(1, std::nullopt)); // used exceeds fallback
    CHECK(take(10, 140));
    budget.release(60);
    CHECK(take(140, 300));    // live availability grew
    budget.release(150);
    CHECK(take(150, 301));
    budget.release(150);
    CHECK(take(SIZE_MAX / 2, SIZE_MAX));
    CHECK(!take(SIZE_MAX, SIZE_MAX));
    budget.release(SIZE_MAX / 2);

    constexpr int count = 8;
    std::thread threads[count];
    std::mutex gate;
    std::condition_variable cv;
    int ready = 0, attempted = 0, admitted = 0;
    for (auto &thread : threads) thread = std::thread([&] {
        std::unique_lock<std::mutex> lock(gate);
        ++ready;
        cv.notify_all();
        cv.wait(lock, [&] { return ready == count; });
        lock.unlock();
        bool held = budget.reserve(25, 30, SIZE_MAX, [] { return std::optional<size_t>(200); });
        lock.lock();
        admitted += held;
        ++attempted;
        cv.notify_all();
        cv.wait(lock, [&] { return attempted == count; });
        lock.unlock();
        if (held) budget.release(25);
    });
    for (auto &thread : threads) thread.join();
    CHECK(admitted == 4);
    CHECK(take(100, 200));
    budget.release(100);

    const char *key = "TEST_ROUTINE_CUDA", *minimum = "TEST_ROUTINE_CUDA_MIN", *cuda = "TEST_CUDA";
    const char *mpfr_key="MPLAPACK_MPFR_SYTRD_CUDA";
    auto trd=[&](long n) {
        return eligible(Routine::sytrd,mpfr_key,minimum,"MPLAPACK_MPFR_CUDA",n);
    };
    unsetenv(mpfr_key);
    unsetenv("MPLAPACK_MPFR_CUDA");
    unsetenv(minimum);
#ifdef _OPENMP
    omp_set_num_threads(9); // no measured default: only the switch opts in
    CHECK(!trd(1024));
    setenv(minimum,"1",1);
    CHECK(!trd(1024));
    setenv(mpfr_key,"1",1);
    CHECK(trd(1));
    unsetenv(mpfr_key);
    unsetenv(minimum);
    omp_set_num_threads(4);
#endif
    CHECK(!trd(127) && trd(128));
    setenv(minimum,"200",1);
    CHECK(!trd(199) && trd(200));
    unsetenv(minimum);
    setenv(mpfr_key,"0",1);
    CHECK(!trd(1024));
    setenv(mpfr_key,"1",1);
    CHECK(!trd(32) && trd(33));
    unsetenv(mpfr_key);
    auto brd=[&](long n) {
        return eligible(Routine::gebrd,"MPLAPACK_MPFR_GEBRD_CUDA",minimum,"MPLAPACK_MPFR_CUDA",n);
    };
    unsetenv("MPLAPACK_MPFR_GEBRD_CUDA");
    CHECK(!brd(191) && brd(192));
    setenv(minimum,"150",1);
    CHECK(!brd(149) && brd(150));
    unsetenv(minimum);
    setenv("MPLAPACK_MPFR_GEBRD_CUDA","1",1);
    CHECK(!brd(128) && brd(129));
    unsetenv("MPLAPACK_MPFR_GEBRD_CUDA");
#ifdef _OPENMP
    omp_set_num_threads(9);
    CHECK(!brd(1024));
    omp_set_num_threads(4); // the checks below use the few-thread table
#endif
    for (auto r : {Routine::steqr, Routine::bdsqr, Routine::sytrd, Routine::gebrd, Routine::qr}) {
        auto on = [&](int n, int vt = 64, int u = 0, int c = 0) {
            return eligible(r, key, minimum, cuda, n, vt, u, c);
        };
        const bool rotations = r == Routine::steqr || r == Routine::bdsqr;
        const int automatic = rotations ? 64 : r == Routine::qr ? 192 : 160, forced = rotations ? 2 : 129;
        unsetenv(key);
        unsetenv(minimum);
        unsetenv(cuda);
        for (auto bad : {"", "yes", "2"}) {
            setenv(key,bad,1);
            CHECK(!on(256));
            unsetenv(key);
            setenv(cuda,bad,1);
            CHECK(on(256));
            unsetenv(cuda);
            setenv("TEST_NGPUS",bad,1);
            unsetenv("TEST_LAPACK");
            CHECK(!globals("TEST_NGPUS","TEST_LAPACK",rotations));
            setenv("TEST_NGPUS","1",1);
            setenv("TEST_LAPACK",bad,1);
            CHECK(globals("TEST_NGPUS","TEST_LAPACK",rotations) == rotations);
            setenv("TEST_LAPACK","0",1);
            CHECK(!globals("TEST_NGPUS","TEST_LAPACK",rotations));
        }
        CHECK(!on(automatic - 1) && on(automatic));
        if (r == Routine::bdsqr) {
            CHECK(!on(128, 0) && !on(128, 63) && !on(128, 128, 1) && !on(128, 0, 0, 63));
            CHECK(on(128, 0, 64) && on(128, 0, 0, 64) && on(128, 64, 64, 64));
        }
        setenv(minimum, "150", 1);
        CHECK(!on(149) && on(150));
        setenv(key, "0", 1);
        CHECK(!on(256));
        setenv(key, "1", 1);
        CHECK(!on(149) && on(150, 1));
        unsetenv(minimum);
        CHECK(!on(forced - 1) && on(forced, 1));
        setenv(cuda, "0", 1);
        CHECK(!on(256));
        unsetenv(cuda);
        unsetenv(key);
        setenv(minimum, "32", 1);
        CHECK(!on(31) && on(32, 32));
        if (r == Routine::bdsqr) CHECK(!on(32, 31));
        for (auto value : {"", "-1", "12x", "99999999999999999999999"}) {
            setenv(minimum, value, 1);
            CHECK(!on(256));
        }
    }
}
