(bld-prev-docs-casper)=

# Building and previewing the documentation on Casper (RECOMMENDED)

```{contents}
:depth: 1
:local:
```

## Initial Casper setup

You don't need to install any software! This is why Casper is the recommended method for building and previewing the docs.

## Building docs on Casper
Casper uses the Podman software for running containers like the one we recommend for building the CTSM documentation. Make sure it's enabled before building: `module load podman`. Then do:

```{include} embed-build-cmd.md
```

See the "Container software or Conda environment" sections for {ref}`Mac <container-or-conda-mac>` or {ref}`Windows <container-or-conda-windows>` for more information on these two methods.

```{tip}
[2026-04-07] If you get an error saying something like `Error: could not find a working conmon binary`, do this and retry:
~~~
module load ncarenv/24.12
module load podman
~~~
The bug making this necessary should hopefully be resolved soon. It has to do with the installation of podman in the module `ncarenv/25.10`; see [this Slack thread](https://ncarhpcusergroup.slack.com/archives/C044MS8N3UP/p1775511217126589) for more information.
```

## Previewing docs on Casper

There are a few different ways to do this.

### Previewing docs on Casper with OnDemand

```{tip}
This will be somewhat easier if your CTSM checkout is in (or symlinked to) your home directory (`$HOME`).
```

The simplest way to preview your built documentation on Casper is to use [NCAR's OnDemand service](https://ondemand.hpc.ucar.edu/pun/sys/dashboard); see its documentation [here](https://ncar-hpc-docs.readthedocs.io/en/latest/compute-systems/ood/). [Open a new Casper Login VNC Desktop session](https://ondemand.hpc.ucar.edu/pun/sys/dashboard/batch_connect/sys/login_desktop_ncar/session_contexts/new) with image quality set to maximum, wait for it to start, then click the "Launch Casper Login VNC Desktop" button. This will open a Linux desktop in your browser. Click on the "Home" icon and navigate to your CTSM checkout, then the `doc/_build/html` directory, then double-click to open the `index.html` file. (If your checkout isn't in your home directory, you'll need to click on `Devices > /` in the sidebar of the window that opens, then navigate all the way to your checkout.) That should open it in the Linux desktop's Firefox, at which point you can browse around as usual.

```{hint}
Note that if you wait too long after opening your Casper Login VNC Desktop session to click the "Launch Casper Login VNC Desktop" button, it goes away and the session completes.
```

```{hint}
Make sure you click the "Launch Casper Login VNC Desktop" button as instructed above. The page with that button also has a link next to "Session ID:", but that only opens a file browser that will not render the HTML.
```

If you rebuild the documentation but don't see your changes updated in the webpage, and the reload button doesn't work, you may need to navigate to a different page and then come back.

```{hint}
Certain math formulas may not seem to render correctly in Casper's Firefox browser. For example, $\overline{\textrm{overlines}}$ may not appear; this happens because they are so thin that they disappear when transmitted through the VNC window. If you experience this problem, right-click on any math on the page and choose Math Settings → Math Renderer → SVG. After a few seconds, all math on the page should re-render and the overlines should be visible.
```

### Previewing docs on Casper via SSH tunnel

If the OnDemand method doesn't work for whatever reason, open a terminal on your local machine and do this:
```shell
ssh YOUR_USERNAME@casper.hpc.ucar.edu echo $((10000 + $(id -u) % 50000))
```

This will print an integer that we will call `YOUR_PORT`.

Then open a new SSH connection to the server like so, replacing `YOUR_PORT` with the integer you got above:
```shell
ssh -L YOUR_PORT:localhost:YOUR_PORT YOUR_USERNAME@casper.hpc.ucar.edu
```

Once that's connected, we're going to spin up a web server. It's best to do this on a compute node rather than a login node. Use the `qinteractive` command to open an interactive session on a Casper compute node. (Find more info about `qinteractive` [here](https://ncar-hpc-docs.readthedocs.io/en/latest/pbs/#qinteractive).)

Once your interactive compute session is open, start the web server in it like so (again replacing `YOUR_PORT`):
```shell
cd /path/to/your/ctsm/repo
cd doc/_build/html
python3 -m http.server YOUR_PORT
```

Now you're ready to view your documentation! Just open a web browser on your computer and navigate to `http://localhost:YOUR_PORT`. You should see a rendered version of the documentation that you can browse as usual.

### Fallback preview method

If neither of the above work, you can download the `doc/_build/html` directory to your computer (e.g., with `scp` or `rsync`) and open `html/index.html` in a web browser.

### A note about previewing the docs

```{include} embed-preview-menu.md
```
