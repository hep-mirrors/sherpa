# The Sherpa event generator framework for high-energy particle collisions

Sherpa is an event-generation framework for high-energy
particle collisions.

For more information, visit [our homepage](http://sherpa-team.gitlab.io)
or our [project site on GitLab](https://gitlab.com/sherpa-team/sherpa).
You can file a bug report on our [issue tracker](https://gitlab.com/sherpa-team/sherpa/issues)
or send us an [e-mail](sherpa-developers@cern.ch).

To install use the commands
```
cmake -S <sherpadir> -B <builddir> [+ optional configuration options, see cmake -LAH]
cmake --build <builddir> [other build options, e.g. -j 8]
cmake --install <builddir>
```

You can then run test, if you like, with:
```
ctest --test-dir <builddir>
```

If you used the configuration option `-DSHERPA_ENABLE_CATCH2` (and
have Catch2 v3) installed, this will also run unit tests.

Required dependencies are LHAPDF and libzip, they can be automaticall installed by adding
the options
```
-DSHERPA_ENABLE_INSTALL_LHAPDF=ON -DSHERPA_ENABLE_INSTALL_LIBZIP=ON
```
to the first `cmake` command. There are some optional features which can be compiled 
into Sherpa, please read the info page (`info Manual/Sherpa.info`) 
or run `cmake -LAH` to find out more about the available options.

Check out our [Getting started section](Manual/source/manual/getting-started.rst) for additional guidance.


## Contributing - AI policy

We recognise that LLMs and other AI-assisted tools can be useful for software development. We do not prohibit their use, but **AI-generated code and content which you choose to commit here is your responsibility**.

Whether you are opening an issue, commenting on an existing discussion, or submitting a merge request, please review and verify AI-generated content before submitting it.

In particular:

- **Code and merge requests:** Do not commit AI-authored commits without carefully checking (and preferably editing) the commit message in addition to the code. Merge request descriptions should be primarily human-authored, concise, and correct to the best of your knowledge. Before you commit code to our repository, we trust that you have checked its content and understand its effects. You should be prepared to explain it to reviewers without resorting to AI.
- **Issues and feature requests:** Make sure that the problem you are reporting actually exists or that the proposed feature addresses a real need. When presenting a bug or issue, include a run card which reproduces the issue. Do not present an LLM's speculation, assumptions or invented details as facts.
- **Comments and discussions:** Please avoid submitting lengthy AI-generated commentary that has not been checked for accuracy or relevance. More text is not necessarily more useful.
- **Documentation:** Verify technical claims, examples and references rather than assuming that generated text is accurate.
- **In all cases:** You should be able to explain and stand behind the content you submit.

The goal is not to discourage the use of AI tools. They can be useful assistants, but they should assist your work rather than replace your understanding of it.

> Do your thinking before asking someone else to do your thinking.

Sherpa maintainers should not be expected to act as the fact-checking, debugging or editing stage for unreviewed AI-generated content. Contributions that contain substantial amounts of unverified or irrelevant generated content may therefore be returned to the contributor or closed without detailed review.

This AI policy is based on that of [Rivet](https://gitlab.com/hepcedar/rivet).
