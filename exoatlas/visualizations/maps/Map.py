# general class for plotting exoplanet populations
# all other maps derive from this one

from ...imports import *
from ..plottables.plottable import *
from ...populations import Population


def clean_pops(initial):
    """
    Make sure the populations are stored as a dictionary,
    with reasonable labels for each as the keys.

    Parameters
    ----------
    initial : dict, list, Population
        A dictionary containing zero or more populations.
        Or, a list of one or more populations.

    Returns
    -------
    pops : dict
        A dictionary containing one or more populations.
    """

    if type(initial) == dict:

        def flatten_dictionary(x):
            """
            Recursively flatten nested dictionaries into one level of dictionary of Populations.
            """
            elements_are_all_populations = True
            flatter_dictionary = {}
            for k1, v1 in x.items():
                if isinstance(v1, Population):
                    flatter_dictionary[k1] = v1
                elif isinstance(v1, dict):
                    for k2, v2 in v1.items():
                        flatter_dictionary[f"{k1}-{k2}"] = v2
                    elements_are_all_populations = False
            if elements_are_all_populations:
                return flatter_dictionary
            else:
                return flatten_dictionary(flatter_dictionary)

        return flatten_dictionary(initial)
    elif type(initial) == list:
        d = {}
        for p in initial:
            key = getattr(p, "_temporary_key", p.label)
            if key is None:
                key = "+"
            if key in d:
                key += "+"  # FIXME! THIS IS SUCH KLUDGE!
            p._temporary_key = key
            d[key] = p
        return d
    else:
        # (otherwise, assume it's already a single population)
        return {initial.label: initial}


class Map:
    # define some defaults
    title = None
    xaxis = None
    yaxis = None
    sliceaxis = None

    def __init__(
        self, xaxis=None, yaxis=None, sliceaxis=None, label=None, ax=None, **kw
    ):
        """
        Initialize a plotting map.

        Parameters
        ----------
        xaxis : Plottable, str, None
            What should the x-positions encode?
        yaxis : Plottable, str, None
            What should the y-positions encode?
        label : str
            What is a label to use for this plot,
            as a key in dictionaries and for filenames?
        ax :
            Into what ax should we place this plot?
            If None, new plotting axes will be created
            when necessary.
        """

        # set up empty populations
        self.populations = {}

        # the matplotlib objects to access the plotted points themselves
        self.scattered = {}

        # the matplotlib objects to access text labels in the plot
        self.annotated = {}

        # the 2-4 quantities being experssed in this plot
        self.plottable = {}

        # set up the x and y axes
        self.plottable["x"] = clean_plottable(xaxis or self.xaxis, **kw)
        self.plottable["y"] = clean_plottable(yaxis or self.yaxis, **kw)
        self.plottable["slice"] = clean_plottable(sliceaxis or self.sliceaxis, **kw)

        # store a label for this map
        self.label = (
            label or f'{self.plottable["x"].source}_x_{self.plottable["y"].source}'
        )

        # apply axis labels, scales, limits appropriately
        for axis in "xy":
            for attribute in ["label", "scale", "lim"]:
                setattr(
                    self, f"{axis}{attribute}", getattr(self.plottable[axis], attribute)
                )

        # assign a plotting ax to this map (maybe)
        self.ax = ax

    def __deepcopy__(self, memo):
        """
        When doing a deepcopy, copy everything except
        the `populations` dictionary, which we might
        not want to carry over.
        """
        cls = self.__class__
        result = cls.__new__(cls)
        memo[id(self)] = result
        for k, v in self.__dict__.items():
            if k == "populations":
                setattr(result, k, {})
            elif k == "pop":
                setattr(result, k, None)
            else:
                setattr(result, k, copy.deepcopy(v, memo))
        return result

    def copy(self):
        """
        Create a blank copy of this Map.
        """
        new = copy.deepcopy(self)
        new.scattered = {}
        new.annotated = {}
        return new

    def __repr__(self):
        """
        How should this plottable axis be represented as a string?
        """
        individual_plottable_strings = [
            f"{k:>6} = {v}" for k, v in self.plottable.items() if v is not None
        ]
        plottable_string = "\n".join(individual_plottable_strings)
        return f"🖼️ {self.__class__.__name__}\n{plottable_string}\n"

    def point_at(self, pop):
        """
        Point this map at a particular population. This will be called
        when building up multiple populations on the same plot.

        If a "slice" axis has been defined, this will also
        create a temporary population that has been limited
        down to a specific data range along that slice.

        Parameters
        ----------
        pop : Population, str, int
            The population to plot. This could be either an
            actual Population object, or a key referring to
            an element of the `self.populations` dictionary.
        """

        if isinstance(pop, Population):
            if pop.label not in self.populations:
                self.pop_key = pop.label
                self.populations[self.pop_key] = pop
            self.pop = self.populations[self.pop_key]

        elif pop in self.populations:
            # if a key, focus on Population from dictionary
            self.pop = self.populations[pop]
            self.pop_key = pop
        else:
            raise ValueError(f"""
            It's not clear how to interpret {pop}
            as a population at which we might point 
            {self}""")

        # slice (limit values along some dimension) if desired
        how_to_slice = self.plottable.get("slice", None)
        if how_to_slice is not None:
            x = how_to_slice.value(self.pop)
            lim = how_to_slice.lim
            ok = (x >= min(lim)) * (x <= max(lim))
            try:
                self.pop = self.pop[ok]
            except IndexError:
                self.pop = None

    @property
    def x(self):
        return self.plottable["x"].value(self.pop)

    @property
    def y(self):
        return self.plottable["y"].value(self.pop)

    @property
    def x_uncertainty(self):
        return self.plottable["x"].uncertainty(self.pop)

    @property
    def y_uncertainty(self):
        return self.plottable["y"].uncertainty(self.pop)

    @property
    def x_uncertainty_lowerupper(self):
        return self.plottable["x"].uncertainty_lowerupper(self.pop)

    @property
    def y_uncertainty_lowerupper(self):
        return self.plottable["y"].uncertainty_lowerupper(self.pop)

    def setup_axes(self, ax=None):
        """
        Set up the axes for this Map.

        Parameters
        ----------
        ax :
            The axes into which this map should be placed.
            If no axes are provided, a new figure + axes will be created
        """

        self.ax = ax or self.ax
        if self.ax is None:
            fi, self.ax = plt.subplots(1, 1, constrained_layout=True)
        assert self.ax is not None
        plt.sca(self.ax)

        """# make sure we're pointing at the axes for this map
        if ax is not None:
            # if an ax is provided, point at that
            self.ax = ax

        # if need be, create a new axes for this map
        try:
            self.ax != None
        except (AttributeError, AssertionError):
            fi, self.ax = plt.subplots(1, 1, constrained_layout=True)

        assert self.ax is not None"""

    def kw(self, pop=None, **kw):
        """
        Do a little decision-making about the plotting keyword
        arguments, pulling defaults from each population where
        needed.

        Parameter
        ---------
        pop : Population, str, int
            The population to plot. This could be either an
            actual Population object, or a key referring to
            an element of the `self.populations` dictionary.
        **kw : dict
            All other keywords will be directed toward
            overwriting individual population defaults.
        """

        # make sure we're pointing at the right population
        if pop != None:
            self.point_at(pop)

        # define some default keywords, which can be over-written
        default = dict(
            alpha=self.pop.alpha,
            zorder=self.pop.zorder,
            label=self.pop.label,
        )

        # if any other keywords are provided, overwrite these defaults
        default.update(**kw)

        return default

    def plot(self, pop, ax=None, annotate_kw={}, **kw):
        """
        Add the points for one population to this map.

        Parameters
        ----------
        pop : Population, str, int
            The population to plot. This could be either an
            actual Population object, or a key referring to
            an element of the `self.populations` dictionary.
        ax :
            Into what ax should we place this plot?
            If None, create a new plotting axes.
        annotate_kw : dict
            Keywords for labeling the planet names.
        **kw : dict
            Any extra keywords will be passed on to `scatter`
        """
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")

            # focus attention on that population
            self.point_at(pop)

            # make sure we're plotting into the appropriate axes
            self.setup_axes(ax=ax)

            # add the scattered points

            these_scattered_points = self.ax.scatter(self.x, self.y, **self.kw(**kw))

            if self.pop_key in self.scattered:
                warnings.warn(f"""
                Key '{self.pop_key}' already exists. This might be fine for plotting, 
                but if you want to access any of the plotted elements to modify them 
                later, you might not be able to because they may have been overwritten.
                Might we please encourage you to give your populations unique labels 
                via the `population.label = "here's some neat label"`?
                """)
            self.scattered[self.pop_key] = these_scattered_points

            # set the scales, limits, labels
            self.refine_axes()

            # add planet or hostname labels
            self.add_system_annotations(annotate_kw=annotate_kw)

    def refine_axes(self):
        """
        Update the basic axes properties after plotting.

        This applies the default scale, limits, and axis
        labels to this Map, after data have been plotted
        in it. Technically, it only needs to be called after
        all populations have been added to a plot, but
        we call it at the end of each `.plot()` to make
        sure it happens at least once.
        """
        # implement the default scales, limiets, labels for the axes
        self.ax.set_xscale(self.xscale)
        self.ax.set_yscale(self.yscale)
        self.ax.set_ylim(*self.ylim)
        self.ax.set_xlim(*self.xlim)
        self.ax.set_xlabel(self.xlabel)
        self.ax.set_ylabel(self.ylabel)

        # if this is a slice, title the axis with the slice limits
        if self.plottable.get("slice", None) is not None:
            s = self.plottable["slice"]
            lim = u.Quantity(s.lim)
            lower = min(lim).to_string(format="latex", precision=2)
            upper = max(lim).to_string(format="latex", precision=2)
            plt.title(
                f"{lower}<{s.symbol}<{upper}".replace("\\mathrm{}", "").replace(
                    "\\;", ""
                ),
                fontsize="small",
            )

    def refine(self, **kw):
        """
        A function that's run at the end of 'build',
        to add models, if desired, to make
        more changes to the plot.

        This is designed to be overwritten.
        """
        pass

    def build(
        self,
        pops={},
        save=False,
        steps=True,
        format="png",
        savefig_kw={},
        legend=False,
        legend_kw={},
        **kw,
    ):
        """
        Build up this map by plotting every population into it.

        Parameters
        ----------
        pops : dict
            A dictionary of populations, with keys as labels values as
            initialized populations. For example,

                pops = {'solarsystem':SolarSystem(),
                        'transiting':TransitingExoplanets()}
        save : bool
            Should we save the figure(s) to files?
        steps : bool
            Should we save intermediate steps,
            with subsets of populations, to files?
        format : str
            What kind of graphics file should be saved?
            Any format allowed by `plt.savefig` is fine;
            we recommend `png` or `pdf`.
        savefig_kw : dict
            Keywords to pass to `plt.savefig` for saving figures.
        legend : bool
            Should we include a legend?
        legend_kw : dict
            Keywords to pass to legend.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")

            # start with a dictionary of populations
            self.populations = clean_pops(pops)

            # set up figure saving
            if save:
                filename = f"{self.label}"
                directory = filename
                mkdir(directory)

            # set up legend defaults
            lkw = dict(frameon=False)
            lkw.update(**legend_kw)

            # loop over all the populations
            for key in self.populations.keys():

                # plot each population, passing plotting keywords to it
                self.plot(key, **kw)

                # make a legend, if requested
                if legend:
                    self.add_legend(**lkw)

                # update filename and save intermediate figures
                if save:
                    filename += f"+{key}"
                    if steps:
                        plt.savefig(f"{directory}/{filename}.{format}", **savefig_kw)

            # save the final figure
            if save and not steps:
                plt.savefig(f"{directory}/{filename}.{format}", **savefig_kw)

    def add_system_annotations(self, annotate_kw={}):
        """
        Add text annotations for planet names.
        FIXME!
        """
        # if requested, label the individual planets in the plot
        if self.pop.annotate_planets:
            kw = dict(**annotate_kw)
            if getattr(self.pop, "zorder", None) is not None:
                kw["zorder"] = self.pop.zorder
            kw.update(**getattr(self.pop, "annotate_kw", {}))
            self.annotate_planets(self.pop_key, **kw)

    def annotate_planets(
        self,
        pop,
        restrictlimits=False,
        adjust=False,
        ha="left",
        va="center",
        format="   {}",
        names=[],
        names_to_avoid=[],
        **kw,
    ):
        """
        Label the planet hosts in whatever population we're pointed at.

        Parameters
        ----------
        pop : Population, str, int
            The population to plot. This could be either an
            actual Population object, or a key referring to
            an element of the `self.populations` dictionary.
        adjust : bool
            Should we try to adjust the annotations to avoid overlap?
        restrictlimits : bool
            Should we plot names only for those planets that fall within
            the map's x and y limits?
        names : list
            Only label planet names or host names that appear in this
            list. If empty, no limits on names.
        **kw : dict
            Any additional keywords will be passed to the `text` command.
        """

        # make sure we're pointing at this population
        self.point_at(pop)

        # make sure we're set to the current axes
        plt.sca(self.ax)

        # define some defaults for the text
        textkw = dict(
            fontsize=6,
            color=self.pop.color,
            alpha=self.pop.alpha,
            zorder=self.pop.zorder,
            clip_on=True,
        )
        textkw.update(**kw)

        # searchable list
        tidynames = [clean(x).lower() for x in names]
        tidynames_to_avoid = [clean(x).lower() for x in names_to_avoid]

        # loop over the elements in the population
        for i in range(len(self.x)):

            # pull out the positions and the name
            x, y, name = self.x[i], self.y[i], self.pop.name()[i]

            tidyname = self.pop.tidyname()[i]
            tidyhost = self.pop.tidyname()[i]
            if len(tidynames) > 0:
                if (tidyname not in tidynames) and (tidyhost not in tidynames):
                    continue
            if len(tidynames_to_avoid) > 0:
                if tidyname in tidynames_to_avoid:
                    continue

            # skip over the planets that aren't within limits
            if restrictlimits:
                try:
                    with np.errstate(invalid="ignore"):
                        if x < np.min(self.xlim) or x > np.max(self.xlim):
                            if y < np.min(self.ylim) or y > np.max(self.ylim):
                                continue
                except TypeError:  # (are there other errors we need to add?)
                    pass

            # store the text plot, so it can be modified
            try:
                assert np.isfinite(x * y)
                self.annotated[name] = plt.text(
                    x, y, format.format(name), ha=ha, va=va, **textkw
                )

            except AssertionError:  # (do we need to add other errors?)
                pass

        if adjust:
            try:
                from adjustText import adjust_text
            except (ModuleNotFoundError, ImportError):
                warnings.warn(
                    "adjust_text not found. Please install it via `pip install adjusttext`"
                )
            adjust_text(
                list(self.annotated.values()),
                arrowprops=dict(
                    arrowstyle="-", color=textkw["color"], alpha=textkw["alpha"] * 0.5
                ),
                ax=self.ax,
            )

    def annotate_hosts(self, pop, restrictlimits=False, once=False, adjust=False, **kw):
        """
        Label the planet hosts in whatever population we're pointed at.

        Parameters
        ----------
        pop : Population, str, int
            The population to plot. This could be either an
            actual Population object, or a key referring to
            an element of the `self.populations` dictionary.
        restrictlimits : bool
            Should we plot names only for those planets that fall within
            the map's x and y limits?
        once : bool
            Should we limit the number of times a host appears
            in the annotations to just once?
        adjust : bool
            Should we try to adjust the annotations to avoid overlap?
        **kw : dict
            Any additional keywords will be passed to the `text` command.
        """

        # make sure we're pointing at this population
        self.point_at(pop)

        # make sure we're set to the current axes
        plt.sca(self.ax)

        # define some defaults for the text
        textkw = dict(
            fontsize=6,
            color=self.pop.color,
            alpha=self.pop.alpha,
            zorder=self.pop.zorder,
            clip_on=True,
        )
        textkw.update(**kw)

        if adjust:
            format = "{}"
            textkw.update(ha="left", va="center")
        else:
            format = "\n{}"
            textkw.update(ha="center", va="top")

        # loop over the elements in the population
        for i in range(len(self.x)):
            # pull out the positions and the name
            x, y, name = self.x[i], self.y[i], self.pop.hostname()[i]

            if once:
                if name in self.annotated:
                    continue

            # skip over the planets that aren't within limits
            if restrictlimits:
                try:
                    with np.errstate(invalid="ignore"):
                        if x < np.min(self.xlim) or x > np.max(self.xlim):
                            if y < np.min(self.ylim) or y > np.max(self.ylim):
                                continue
                except TypeError:  # (are there other errors we need to add?)
                    pass

            # store the text plot, so it can be modified
            try:
                assert np.isfinite(x * y)
                self.annotated[name] = plt.text(x, y, format.format(name), **textkw)

            except AssertionError:  # (do we need to add other errors?)
                pass

        if adjust:
            try:
                from adjustText import adjust_text
            except (ModuleNotFoundError, ImportError):
                warnings.warn(
                    "adjust_text not found. Please install it via `pip install adjusttext`"
                )
            adjust_text(
                list(self.annotated.values()),
                arrowprops=dict(
                    arrowstyle="-", color=textkw["color"], alpha=textkw["alpha"] * 0.5
                ),
                ax=self.ax,
            )

    def connect_planets(self, pop, **kw):
        """
        Identify all the multiplanet systems,
        and draw lines connecting the planets
        within each individual system.

        Parameters
        ----------
        pop : Population, str, int
            The population to plot. This could be either an
            actual Population object, or a key referring to
            an element of the `self.populations` dictionary.
        **kw : dict
            Any keywords will overwrite the defaults
            going into the `.plot()` function call.
        """

        # make sure we're pointing at this population
        self.point_at(pop)

        # make sure we're set to the current axes
        plt.sca(self.ax)

        # define some defaults for the lines
        linekw = dict(color=self.pop.color, alpha=self.pop.alpha * 0.5, zorder=-100)

        # overwrite those defaults if kw are provided
        linekw.update(**kw)

        original_pop = self.pop
        for hostname in np.unique(self.pop.hostname()):
            friends = self.pop[hostname]
            self.pop = friends
            x, y = self.x, self.y
            i = np.argsort(x)
            plt.plot(x[i], y[i], **linekw)
            self.pop = original_pop

    def adjust_annotations(self, **kw):
        """
        Try to adjust annotations to minimize overlaps.

        (experimental)

        This will adjust all annotations,
        trying to prevent overlaps,
        drawing lines from text back to points.
        """

        try:
            from adjustText import adjust_text
        except (ModuleNotFoundError, ImportError):
            warnings.warn(
                "adjust_text not found. Please install it via `pip install adjusttext`"
            )

        adjust_text(
            list(self.annotated.values()),
            arrowprops=dict(arrowstyle="-", **kw),
            ax=self.ax,
        )

    def remove_xlabel(self):
        """
        Remove the xlabel and xticklabels from this map.
        """
        plt.setp(self.ax.get_xticklabels(), visible=False)
        self.ax.set_xlabel("")

    def remove_ylabel(self):
        """
        Remove the ylabel and xticklabels from this map.
        """
        plt.setp(self.ax.get_yticklabels(), visible=False)
        self.ax.set_ylabel("")

    def ticks_simplify_exponents(self, which="xy"):
        if "x" in which:
            self.ax.xaxis.set_major_formatter(FormatStrFormatter("%d"))
        if "y" in which:
            self.ax.yaxis.set_major_formatter(FormatStrFormatter("%d"))

    def ticks_enforce_multiple_oom(self, which="xy"):
        if "x" in which:
            loc = LogLocator(base=10, numticks=3)
            self.ax.xaxis.set_major_locator(loc)
        if "y" in which:
            loc = LogLocator(base=10, numticks=3)
            self.ax.yaxis.set_major_locator(loc)

    def add_legend(self, outside=False, frameon=False, **kw):
        plt.sca(self.ax)
        legendkw = dict()
        legendkw["frameon"] = frameon
        if outside:
            legendkw["bbox_to_anchor"] = (1, 1)
            legendkw["loc"] = "upper left"
        legendkw.update(**kw)
        legend = plt.legend(**legendkw)
        legend.set_in_layout(False)
