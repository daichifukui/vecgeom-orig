# MR comment commands for VecGeom CI

The handler in `scripts/ci/comment_bot.py` accepts GitLab merge-request Note
Hooks. It starts selected CI configurations or retries finished jobs through
the GitLab API. **Commands are available only after a maintainer deploys the
handler and connects the webhook.** The repository files alone do not enable it.

## Commands

Post a command as the complete text of a new MR comment:

```text
/ci run lcg_cuda
/ci run lcg_cpu compiler=gcc14 build=Debug backend=vc option=AVX
/ci run ALICE config=NOSURF_NAVINDEX_ROOT
/ci retry lcg_cuda backend=vc build=Release
/ci retry 86565525
```

Groups are `ALICE`, `lcg_cpu`, `lcg_cuda` and `all`. LCG selectors are `compiler`,
`build`, `backend` and `option`; ALICE accepts its existing configuration name
through `config`. `all` accepts no selectors. A run creates a pipeline on the
MR source branch with matching group/configuration variables; an individual LCG
configuration can be selected with all four selectors. Nonselected groups,
including general checks, are omitted from a group-only run.

Retry selects matching finished jobs in the latest pipeline at the MR head,
or the explicit numeric job ID. It requires the selected jobs to be finished
and on the MR source branch at its current revision. It does not cancel running jobs. If a group is
absent from the latest pipeline, use `run` to create it.

The source branch must include `VECGEOM_CI_CONTROL_VERSION: "1"` and the CI
selectors from this change; older branches must be rebased first. Fork MRs are
not supported by this initial implementation. Commands require Developer access
or higher in VecGeom/VecGeom and an open same-project MR. The handler fetches
the actual comment and membership from GitLab rather than trusting webhook
body/author fields. It acts only on project 981 at gitlab.cern.ch.

## Deploy and connect

Build the supplied container recipe from the repository root:

```sh
docker build -f scripts/ci/comment-bot.Dockerfile -t vecgeom-ci-comment-bot .
```

The service requires:

- `VECGEOM_CI_BOT_TOKEN`: a dedicated project-scoped API token with Developer
  access sufficient to read membership/MRs and start/retry CI.
- `VECGEOM_CI_WEBHOOK_SECRET`: the secret configured on the GitLab webhook.
- A writable persistent volume at `/data` for SQLite command state. The image
  runs as UID/GID 10001. `VECGEOM_CI_BOT_STATE` can change the database path.
- One service instance behind an HTTPS reverse proxy, exposing `/gitlab-note`
  on port 8080. `/healthz` is the health endpoint; `PORT` can change the port.

After deployment, configure a project webhook for comment events pointing to
`https://<service-host>/gitlab-note`, with the same webhook secret. The service
checks the `X-Gitlab-Token` header and processes only newly created MR comments.
Other events and edits do not execute commands. The HTTPS endpoint, persistent
storage and token must be supplied by the service maintainer; they have not
been provisioned by this repository change.

Command results and pipeline/job URLs are returned in the webhook HTTP response.
This initial version does not post acknowledgement comments or formal approvals.
The resulting CI pipelines/jobs are visible in GitLab.

## Redelivery and recovery

The handler reserves each note ID in persistent state before changing CI.
A redelivered event returns its recorded result and does not execute it again.
If the process stops or an API request fails after reservation, the outcome may
be partial or unknown. Inspect the pipeline/job history before posting a fresh
command. Retain the state volume across restarts. A new comment has a new note
ID; editing an old command does not request another run.

## Validation

Run the focused tests with:

```sh
python3 -m unittest discover -s test/ci -v
```

They use a fake GitLab API and cover parsing, group/cell selection, Developer
access, project/fork restrictions, current-head checks, retry preconditions and
duplicate prevention. They create no remote jobs. GitLab CI simulations also
check that group and cell selectors produce only the requested jobs.

## Independence from Jenkins

The existing `/spi-jenkins/project/VecGeom-gitlab` URL is a Jenkins GitLab-plugin
receiver. It triggers Jenkins jobs; it does not host this Python handler.
The final command endpoint must be independent of Jenkins so Jenkins can be
retired. Keep the old hook during qualification, validate the new Comments
webhook against the independent service, then remove the old Jenkins hook at
cutover. No Jenkins job or webhook has been modified by this implementation.
