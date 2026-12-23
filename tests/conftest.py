"""The default suite includes local R integration. Hosted CI opts out explicitly."""


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "local_r: requires the configured local R installations and libraries",
    )
