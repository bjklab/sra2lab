# Retries wait before trying again (see process_samples()); skip the waits in
# the tests, which never need them.
local_mocked_bindings(retry_sleep = function(seconds) invisible(NULL),
                      .env = teardown_env())
