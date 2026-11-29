#include "sirius/app/cli/command_router.h"

#include "sirius/app/cli/config_command.h"
#include "sirius/app/cli/info_command.h"
#include "sirius/app/config/config_schema.h"

#include <gtest/gtest.h>

#include <nlohmann/json.hpp>

#include <array>
#include <string>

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
