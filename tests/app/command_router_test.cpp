#include "sirius/app/cli/command_router.h"

#include "sirius/app/cli/config_command.h"
#include "sirius/app/cli/info_command.h"
#include "sirius/app/config/config_schema.h"
#include "sirius/base/windows_workload.h"

#include <gtest/gtest.h>

#include <nlohmann/json.hpp>

#include <array>
#include <atomic>
#include <string>
#include <thread>
#include <vector>

namespace sirius::app::test {

namespace {

int InvokeRouter(CommandRouter& router, std::initializer_list<std::string> values) {
    std::vector<std::string> storage(values);
    std::vector<char*> argv;
    argv.reserve(storage.size());
    for (std::string& value : storage) {
        argv.push_back(value.data());
    }
    return router.Run(static_cast<int>(argv.size()), argv.data());
}

}  // namespace

TEST(CommandRouter, UnknownCommandReturnsFailure) {
    CommandRouter router;
    EXPECT_EQ(InvokeRouter(router, {"sirius", "definitely-not-a-command"}), 1);
}

TEST(CommandRouter, NoCommandStillPrintsHelpSuccessfully) {
    CommandRouter router;
    EXPECT_EQ(InvokeRouter(router, {"sirius"}), 0);
}

TEST(CommandRouter, ShortHelpAndHelpCommandShowUsage) {
    for (const auto& line : {std::vector<std::string>{"sirius", "render", "-h"},
                             std::vector<std::string>{"sirius", "-h", "render"},
                             std::vector<std::string>{"sirius", "help", "render"}}) {
        CommandRouter router;
        std::vector<std::string> storage = line;
        std::vector<char*> argv;
        for (std::string& value : storage) argv.push_back(value.data());
        ::testing::internal::CaptureStdout();
        const int code = router.Run(static_cast<int>(argv.size()), argv.data());
        const std::string output = ::testing::internal::GetCapturedStdout();
        EXPECT_EQ(code, 0) << ::testing::PrintToString(line);
        EXPECT_NE(output.find("Usage: sirius render"), std::string::npos)
            << ::testing::PrintToString(line);
    }
    CommandRouter router;
    EXPECT_EQ(InvokeRouter(router, {"sirius", "-h"}), 0);
    EXPECT_EQ(InvokeRouter(router, {"sirius", "help", "nothing"}), 1);
}

TEST(CommandRouter, InfoMetricsMarksCosmologicalMetricsExperimental) {
    InfoCommand command;
    GlobalOptions globals;
    globals.json_output = true;
    SiriusConfig config = SiriusConfig::Defaults();
    ::testing::internal::CaptureStdout();
    ASSERT_EQ(command.Execute({"metrics"}, globals, config), 0);
    const auto report = nlohmann::json::parse(::testing::internal::GetCapturedStdout());
    int marked = 0;
    for (const auto& metric : report) {
        const std::string name = metric.at("name");
        const bool cosmological = name.find("Sitter") != std::string::npos;
        EXPECT_EQ(metric.at("experimental").get<bool>(), cosmological) << name;
        marked += cosmological;
    }
    EXPECT_EQ(marked, 2);
}

TEST(CommandRouter, ExplicitMissingConfigPropagatesFailure) {
    CommandRouter router;
    EXPECT_EQ(InvokeRouter(router, {"sirius", "--config", "/definitely/absent/sirius.json", "info",
                                    "system"}),
              1);
    ::testing::internal::CaptureStdout();
    const int code = InvokeRouter(
        router, {"sirius", "--json", "--config", "/definitely/absent/sirius.json", "render"});
    const auto report = nlohmann::json::parse(::testing::internal::GetCapturedStdout());
    EXPECT_EQ(code, 1);
    EXPECT_EQ(report.at("success"), false);
    EXPECT_EQ(report.at("state"), "Failed");
    EXPECT_EQ(report.at("phase"), "configuration");
    EXPECT_NE(report.at("error").get<std::string>().find("sirius.json"), std::string::npos);
}

TEST(CommandRouter, OnlyRenderingCommandLinesStartRenderer) {
    const auto starts = [](std::vector<std::string> values) {
        CommandRouter router;
        std::vector<char*> argv;
        for (std::string& value : values) argv.push_back(value.data());
        return router.StartsRenderer(static_cast<int>(argv.size()), argv.data());
    };
    for (const std::vector<std::string>& light :
         std::vector<std::vector<std::string>>{{},
                                               {"sirius"},
                                               {"sirius", "help"},
                                               {"sirius", "--help"},
                                               {"sirius", "--version"},
                                               {"sirius", "-h"},
                                               {"sirius", "render", "-h"},
                                               {"sirius", "help", "render"},
                                               {"sirius", "render", "--help"},
                                               {"sirius", "info", "system"},
                                               {"sirius", "--json", "info", "readiness"},
                                               {"sirius", "--config", "render", "config", "show"},
                                               {"sirius", "definitely-not-a-command"}})
        EXPECT_FALSE(starts(light)) << ::testing::PrintToString(light);
    for (const std::vector<std::string>& heavy : std::vector<std::vector<std::string>>{
             {"sirius", "render"},
             {"sirius", "view"},
             {"sirius", "render", "-h", "360"},  // -h with a value is the height.
             {"sirius", "--json", "--config", "info", "render"},
             {"sirius", "-v", "view"},
             {"sirius", "--width", "64"}})  // Implicit render syntax.
        EXPECT_TRUE(starts(heavy)) << ::testing::PrintToString(heavy);
}

TEST(CommandRouter, FirstInterruptCancelsUntilTheScopeEnds) {
#if defined(_WIN32)
    EXPECT_EQ(base::HandleInterrupt(0), 0);  // Nothing to stop: default action.
    std::atomic<int> cancels{0};
    std::thread handler;
    int handled = 0;
    {
        const base::InterruptScope outer;
        const base::InterruptScope inner([&cancels] { ++cancels; });
        EXPECT_FALSE(base::StopRequested());
        handler = std::thread([&handled] { handled = base::HandleInterrupt(0); });  // Ctrl+C.
        while (cancels < 2) std::this_thread::yield();
        EXPECT_TRUE(base::StopRequested());
        EXPECT_EQ(base::HandleInterrupt(0), 0);  // A second request ends the process.
    }
    handler.join();
    EXPECT_NE(handled, 0);
#endif
    const base::InterruptScope next;
    EXPECT_FALSE(base::StopRequested());
}

TEST(CommandRouter, InfoRejectsEmptyAndSurplusArguments) {
    InfoCommand command;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(command.Execute({"system", "ignored"}, globals, config), 1);
    EXPECT_EQ(command.Execute({""}, globals, config), 1);
    EXPECT_EQ(command.Execute({"--unknown"}, globals, config), 1);
}

TEST(CommandRouter, ConfigRejectsMalformedSubcommandArguments) {
    ConfigCommand command;
    GlobalOptions globals;
    SiriusConfig config = SiriusConfig::Defaults();
    EXPECT_EQ(command.Execute({"show", "ignored"}, globals, config), 1);
    EXPECT_EQ(command.Execute({"paths", "ignored"}, globals, config), 1);
    EXPECT_EQ(command.Execute({"validate", "--unknown"}, globals, config), 1);
    EXPECT_EQ(command.Execute({"init", "--output"}, globals, config), 1);
    EXPECT_EQ(command.Execute({"init", "--unknown", "path"}, globals, config), 1);
}

}  // namespace sirius::app::test
